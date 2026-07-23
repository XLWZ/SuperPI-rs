//! Rust port of the PI (π) calculation program originally written in C.
//!
//! This work is based on the original C implementation and subsequent
//! modifications by the following authors:
//!
//! - Original Copyright (C) 1999 Takuya OOURA <ooura@mmm.t.u-tokyo.ac.jp>
//! - Modifications Copyright (C) 2004, 2006 Dara Hazeghi <dhazeghi@yahoo.com>
//!
//! Rust port and additional changes Copyright (C) 2026 W.Z <xlwzforever@outlook.com>
//!
//! Permission is hereby granted, free of charge, to any person obtaining a copy
//! of this software and associated documentation files (the "Software"), to deal
//! in the Software without restriction, including without limitation the rights
//! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
//! copies of the Software, and to permit persons to whom the Software is
//! furnished to do so, subject to the following conditions:
//!
//! The above copyright notices and this permission notice shall be included in
//! all copies or substantial portions of the Software.
//!
//! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
//! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
//! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
//! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
//! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
//! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
//! SOFTWARE.

mod dgtint;

mod fftsg;

use bytemuck;
use dgtint::dgtint_buffer::DgtIntBuffer;
use dgtint::{DGT_INT_MAX, mul_radix_test};
use std::fs::OpenOptions;
use std::io::{BufRead, BufWriter};
use std::{
    env,
    error::Error,
    io::{self, Write},
};

const PI_FFTC_VER: &str = "ver. LG1.1.2-MP1.5.2a.memsave";

const F64_ERROR_MARGIN: f64 = 0.4; // must be < 0.5

const DGT_PACK: usize = 10;
const DGT_PACK_LINE: usize = 5;
const DGT_LINE_BLOCK: usize = 20;

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = env::args().collect();
    cfg_select! {
        not(feature="quiet_out") => println!("Calculation of PI using FFT and AGM, {PI_FFTC_VER}")
    }

    let mut nfft: usize = if args.len() != 2 {
        println!("\nUsage: {} digits", args[0]);
        println!("\nNumber of digits of pi to calculation?");
        io::stdout().flush()?;

        let mut input = String::new();
        io::stdin().read_line(&mut input)?;
        input.trim().parse()?
    } else {
        args[1].parse()?
    };

    cfg_select! {
        not(feature="quiet_out") => println!("initializing...")
    }

    nfft /= 4;
    let start_time = cpu_time::ProcessTime::now();
    nfft = nfft.next_power_of_two();
    let n = nfft + 2;
    let mut a = DgtIntBuffer::new(n);
    let mut b = DgtIntBuffer::new(n);
    let mut c = DgtIntBuffer::new(n);
    let mut e = DgtIntBuffer::new(n);
    let mut i1 = DgtIntBuffer::new(n);
    let mut i2 = DgtIntBuffer::new(n);
    let mut d1 = vec![0f64; nfft + 2].into_boxed_slice();
    let mut d2 = vec![0f64; nfft + 2].into_boxed_slice();
    let mut d3 = vec![0f64; nfft + 2].into_boxed_slice();

    /* ---- radix test ---- */
    let mut log10_radix = 1;
    let mut radix = 10;
    let mut err = mul_radix_test(n, radix, nfft, &mut d1);
    err += f64::EPSILON * (n as f64 * radix as f64 * radix as f64 / 4f64);
    while 100f64 * err < F64_ERROR_MARGIN && radix <= DGT_INT_MAX / 20 {
        err *= 100f64;
        log10_radix += 1;
        radix *= 10;
    }
    cfg_select! {
        not(feature="quiet_out") => {
            println!("nfft= {nfft}\nradix= {radix}\n error_margin= {:?}", err);
            println!("calculation {} digits of PI...", log10_radix * (n as i32 - 2));
        }
    }
    /*
     * ---- a formula based on the AGM (Arithmetic-Geometric Mean) ----
     *   c = sqrt(0.125);
     *   a = 1 + 3 * c;
     *   b = sqrt(a);
     *   e = b - 0.625;
     *   b = 2 * b;
     *   c = e - c;
     *   a = a + e;
     *   npow = 4;
     *   do {
     *       npow = 2 * npow;
     *       e = (a + b) / 2;
     *       b = sqrt(a * b);
     *       e = e - b;
     *       b = 2 * b;
     *       c = c - e;
     *       a = e + b;
     *   } while (e > SQRT_SQRT_EPSILON);
     *   e = e * e / 4;
     *   a = a + b;
     *   pi = (a * a - e - e / 2) / (a * c - e) / npow;
     * ---- modification ----
     *   This is a modified version of Gauss-Legendre formula
     *   (by T.Ooura). It is faster than original version.
     * ---- reference ----
     *   1. E.Salamin,
     *      Computation of PI Using Arithmetic-Geometric Mean,
     *      Mathematics of Computation, Vol.30 1976.
     *   2. R.P.Brent,
     *      Fast Multiple-Precision Evaluation of Elementary Functions,
     *      J. ACM 23 1976.
     *   3. D.Takahasi, Y.Kanada,
     *      Calculation of PI to 51.5 Billion Decimal Digits on
     *      Distributed Memoriy Parallel Processors,
     *      Transactions of Information Processing Society of Japan,
     *      Vol.39 No.7 1998.
     *   4. T.Ooura,
     *      Improvement of the PI Calculation Algorithm and
     *      Implementation of Fast Multiple-Precision Computation,
     *      Information Processing Society of Japan SIG Notes,
     *      98-HPC-74, 1998.
     */
    /* ---- c = 1 / sqrt(8) ---- */
    c.invisqrt(n, radix, 8, &mut i1, &mut i2, nfft, &mut d1, &mut d2);
    /* ---- a = 1 + 3 * c ---- */
    e.imul(n, radix, Some(&c), 3);
    a.sscanf(n, log10_radix, "1");
    a.add(n, radix, None, Some(&e));
    /* ---- b = sqrt(a) ---- */
    b.sqrt(n, radix, Some(&a), &mut i1, &mut i2, nfft, &mut d1, &mut d2);
    /* ---- e = b - 0.625 ---- */
    e.sscanf(n, log10_radix, "0.625");
    e.sub(n, radix, Some(&b), None);
    /* ---- b = 2 * b ---- */
    b.add(n, radix, None, None);
    /* ---- c = e - c ---- */
    c.sub(n, radix, Some(&e), None);
    /* ---- a = a + e ---- */
    a.add(n, radix, None, Some(&e));
    cfg_select! {
        not(feature="quiet_out") => println!("AGM iteration")
    }
    let mut npow = 4;
    let mut elap_time = start_time.elapsed();

    loop {
        let start_loop_time = cpu_time::ProcessTime::now();
        npow *= 2;
        /* ---- e = (a + b) / 2 ---- */
        e.add(n, radix, Some(&a), Some(&b));
        e.idiv_2(n, radix, None);
        /* ---- b = sqrt(a * b) ---- */
        a.mul(
            n,
            radix,
            None,
            Some(&b),
            &mut i1,
            nfft,
            &mut d1,
            &mut d2,
            &mut d3,
        );
        b.sqrt(n, radix, Some(&a), &mut i1, &mut i2, nfft, &mut d1, &mut d2);
        /* ---- e = e - b ---- */
        e.sub(n, radix, None, Some(&b));
        /* ---- b = 2 * b ---- */
        b.add(n, radix, None, None);
        /* ---- c = c - e ---- */
        c.sub(n, radix, None, Some(&e));
        /* ---- a = e + b ---- */
        a.add(n, radix, Some(&e), Some(&b));
        /* ---- convergence check ---- */
        let nprc = if e.sign() == 0 { n as i32 } else { -e.exp() };
        let loop_time = start_loop_time.elapsed();
        elap_time += loop_time;
        cfg_select! {
            not(feature="quiet_out") => println!("precision= {}: {:.2} sec", 4 * nprc * log10_radix, loop_time.as_secs_f64())
        }
        if !(4 * nprc <= (n as i32)) {
            break;
        }
    }
    let start_time = cpu_time::ProcessTime::now();
    /* ---- e = e * e / 4 (half precision) ---- */
    e.idiv_2(n, radix, None);
    e.squh(n, radix, None, nfft, &mut d1);
    /* ---- a = a + b ---- */
    a.add(n, radix, None, Some(&b));
    /* ---- a = (a * a - e - e / 2) / (a * c - e) / npow ---- */
    c.mulhf(n, radix, Some(&a), None, &mut i1, nfft, &mut d1, &mut d2);
    c.sub(n, radix, None, Some(&e));
    b.inv(n, radix, Some(&c), &mut i1, &mut i2, nfft, &mut d2, &mut d3);
    a.squhf_use_infft(n, radix, &mut d1, None, &mut i1, nfft, &mut d2);
    a.sub(n, radix, None, Some(&e));
    e.idiv_2(n, radix, None);
    a.sub(n, radix, None, Some(&e));
    a.mul(
        n,
        radix,
        None,
        Some(&b),
        &mut i1,
        nfft,
        &mut d1,
        &mut d2,
        &mut d3,
    );
    a.idiv(n, radix, None, npow);
    /* ---- output ---- */
    let dgt: &mut [u8] = bytemuck::cast_slice_mut(&mut d1);
    let dgt_len = a.sprintf(n - 1, log10_radix, dgt)?;
    let dgt = &dgt[..dgt_len.min(dgt.len())];
    elap_time += start_time.elapsed();

    let mut filename = format!("pi{}.txt", log10_radix * (n as i32 - 2));

    let f_out = OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(true)
        .open(filename.clone())?;
    let mut f_writer = BufWriter::new(f_out);
    cfg_select! {
        not(feature="quiet_out") => println!("writing {}...", filename)
    }
    let mut dgt_rest = &dgt[..];
    let (mut j, mut k, mut l) = (0, 0, 0);
    for (idx, d) in dgt.iter().enumerate() {
        if *d == b'e' && idx != 0 {
            dgt_rest = &dgt[idx..];
            break;
        }
        if !(*d).is_ascii_digit() {
            if (*d).is_ascii_alphabetic() {
                f_writer.write_all(b"\n\n")?;
            }
            f_writer.write_all(&[*d, b'\n', b'\n'])?;
            j = 0;
            k = 0;
            l = 0;
            continue;
        }
        f_writer.write_all(&[*d])?;
        j += 1;
        if j >= DGT_PACK {
            j = 0;
            k += 1;
            if k >= DGT_PACK_LINE {
                k = 0;
                writeln!(f_writer)?;
                l += 1;
                if l >= DGT_LINE_BLOCK {
                    l = 0;
                    writeln!(f_writer)?;
                }
            } else {
                f_writer.write_all(b" ")?;
            }
        }
    }
    // Output the exponent part (including leading 'e', stop at null or end)
    let exp_bytes = if let Some(null_pos) = dgt_rest.iter().position(|&b| b == 0) {
        &dgt_rest[..null_pos]  // include 'e' and exponent, stop before null
    } else {
        dgt_rest  // go to end (shouldn't happen with null-termination)
    };
    writeln!(f_writer, "\n{}", str::from_utf8(exp_bytes)?)?;
    f_writer.into_inner()?;
    drop(d3);
    drop(d2);
    drop(d1);
    drop(i2);
    drop(i1);
    drop(e);
    drop(c);
    drop(b);
    drop(a);
    /* ---- difftime ---- */
    println!("{:.2} sec. (real time)", elap_time.as_secs_f64());

    /* don't quite before allowing the user to see all output */
    if args.len() != 2 {
        io::stdin().lock().read_line(&mut filename)?;

        println!("Hit RETURN to exit.");
        io::stdin().lock().read_line(&mut filename)?;
    }

    Ok(())
}
