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

use std::cmp::Ordering;

use super::DgtInt;
use super::DgtIntBuffer;

impl DgtIntBuffer {
    pub fn inv(
        &mut self,
        n: usize,
        radix: i32,
        input: Option<&Self>,
        tmp1: &mut Self,
        tmp2: &mut Self,
        nfft: usize,
        tmp1fft: &mut [f64],
        tmp2fft: &mut [f64],
    ) -> i8 {
        let (insgn, inexp) = match input {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let indigits = input.map(|r| &*r.digits);

        if insgn == 0 {
            return -1;
        }
        let mut nfft_nwt = get_nfft_init(radix, nfft);
        let mut n_nwt = (nfft_nwt + 2).min(n);
        inv_init(n_nwt, radix, insgn, inexp, indigits, self);
        let mut thr = 8;
        loop {
            n_nwt = (nfft_nwt + 2).min(n);
            let prc = inv_newton(
                n_nwt, radix, input, self, tmp1, tmp2, nfft_nwt, tmp1fft, tmp2fft,
            );
            if cfg!(debug_assertions) {
                println!("n={n_nwt}, nfft={nfft_nwt}, prc={prc}");
            }
            if thr * nfft_nwt >= nfft {
                thr = 0;
                if 2 * prc <= n_nwt as i32 - 2 {
                    nfft_nwt >>= 1;
                }
            } else {
                if 3 * prc < n_nwt as i32 - 2 {
                    nfft_nwt >>= 1;
                }
            }
            nfft_nwt <<= 1;
            if nfft_nwt > nfft {
                break;
            }
        }
        0
    }

    pub fn sqrt(
        &mut self,
        n: usize,
        radix: i32,
        input: Option<&Self>,
        tmp1: &mut DgtIntBuffer,
        tmp2: &mut DgtIntBuffer,
        nfft: usize,
        tmp1fft: &mut [f64],
        tmp2fft: &mut [f64],
    ) -> i8 {
        let (insgn, inexp) = match input {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let indigits = input.map(|r| &*r.digits);

        match insgn.cmp(&0) {
            Ordering::Less => return -1,
            Ordering::Equal => {
                self.load_0(n, radix);
                return 0;
            }
            _ => {}
        }
        let mut nfft_nwt = get_nfft_init(radix, nfft);
        let mut n_nwt = (nfft_nwt + 2).min(n);
        sqrt_init(n_nwt, radix, insgn, inexp, indigits, self, tmp1);
        let mut n_tmp1fft = 0;
        let mut thr = 8;
        loop {
            n_nwt = (nfft_nwt + 2).min(n);
            let prc = sqrt_newton(
                n_nwt,
                radix,
                input,
                self,
                tmp1,
                tmp2,
                nfft_nwt,
                tmp1fft,
                tmp2fft,
                &mut n_tmp1fft,
            );
            if cfg!(debug_assertions) {
                println!("n={n_nwt}, nfft={nfft_nwt}, prc={prc}");
            }
            if thr * nfft_nwt >= nfft {
                thr = 0;
                if 2 * prc <= n_nwt as i32 - 2 {
                    nfft_nwt >>= 1;
                }
            } else {
                if 3 * prc < n_nwt as i32 - 2 {
                    nfft_nwt >>= 1;
                }
            }
            nfft_nwt <<= 1;
            if nfft_nwt > nfft {
                break;
            }
        }
        0
    }

    pub fn invisqrt(
        &mut self,
        n: usize,
        radix: i32,
        input: i32,
        tmp1: &mut DgtIntBuffer,
        tmp2: &mut DgtIntBuffer,
        nfft: usize,
        tmp1fft: &mut [f64],
        tmp2fft: &mut [f64],
    ) -> i8 {
        if input <= 0 {
            return -1;
        }
        let mut nfft_nwt = get_nfft_init(radix, nfft);
        let mut n_nwt = (nfft_nwt + 2).min(n);
        invisqrt_init(n_nwt, radix, input, self);
        let mut thr = 8;
        loop {
            n_nwt = (nfft_nwt + 2).min(n);
            let prc = invisqrt_newton(
                n_nwt, radix, input, self, tmp1, tmp2, nfft_nwt, tmp1fft, tmp2fft,
            );
            if cfg!(debug_assertions) {
                println!("n={n_nwt}, nfft={nfft_nwt}, prc={prc}");
            }
            if thr * nfft_nwt >= nfft {
                thr = 0;
                if 2 * prc <= n_nwt as i32 - 2 {
                    nfft_nwt >>= 1;
                }
            } else {
                if 3 * prc < n_nwt as i32 - 2 {
                    nfft_nwt >>= 1;
                }
            }
            nfft_nwt <<= 1;
            if nfft_nwt > nfft {
                break;
            }
        }
        0
    }
}

fn get_nfft_init(radix: i32, nfft_max: usize) -> usize {
    let mut r = radix as f64;
    let mut nfft_init = 1;

    loop {
        r *= r;
        nfft_init <<= 1;
        if !(f64::EPSILON * r < 1f64 && nfft_init < nfft_max) {
            break;
        }
    }
    nfft_init
}

fn inv_init(
    n: usize,
    radix: i32,
    insgn: i8,
    inexp: i32,
    indigits: Option<&[DgtInt]>,
    out: &mut DgtIntBuffer,
) {
    out.sign = insgn;
    let mut outexp = -inexp;
    let mut din = 1f64 / unexp_mp2d(n, radix, indigits, &out.digits);
    while din < 1f64 {
        din *= radix as f64;
        outexp -= 1;
    }
    out.exp = outexp;
    unexp_d2mp(n, radix, din, &mut out.digits);
}

fn sqrt_init(
    n: usize,
    radix: i32,
    _insgn: i8,
    inexp: i32,
    indigits: Option<&[DgtInt]>,
    out: &mut DgtIntBuffer,
    out_rev: &mut DgtIntBuffer,
) {
    out.sign = 1;
    out_rev.sign = 1;
    let mut outexp = inexp;
    let mut din = unexp_mp2d(n, radix, indigits, &out.digits);
    if outexp % 2 != 0 {
        din *= radix as f64;
        outexp -= 1;
    }
    outexp /= 2;
    din = din.sqrt();
    if din < 1f64 {
        din *= radix as f64;
        outexp -= 1;
    }
    out.exp = outexp;
    unexp_d2mp(n, radix, din, &mut out.digits);
    outexp = -outexp;
    din = 1f64 / din;
    while din < 1f64 {
        din *= radix as f64;
        outexp -= 1;
    }
    out_rev.exp = outexp;
    unexp_d2mp(n, radix, din, &mut out_rev.digits);
}

fn invisqrt_init(n: usize, radix: i32, input: i32, out: &mut DgtIntBuffer) {
    out.sign = 1;
    let mut outexp = 0;
    let mut dout = (1f64 / input as f64).sqrt();
    while dout < 1f64 {
        dout *= radix as f64;
        outexp -= 1;
    }
    out.exp = outexp;
    unexp_d2mp(n, radix, dout, &mut out.digits);
}

fn unexp_d2mp(n: usize, radix: i32, mut din: f64, out: &mut [DgtInt]) {
    let mut x;
    for out_digit in out[0..n].iter_mut() {
        x = din as i32;
        if x >= radix {
            x = radix - 1;
            din = radix as f64;
        }
        din = radix as f64 * (din - x as f64);
        *out_digit = x as DgtInt;
    }
}

fn unexp_mp2d(n: usize, radix: i32, input: Option<&[DgtInt]>, fallback: &[DgtInt]) -> f64 {
    macro_rules! read {
        ($src:expr, $idx: expr) => {
            if let Some(r) = $src {
                r[$idx] as f64
            } else {
                fallback[$idx] as f64
            }
        };
    }

    let d1_radix = 1f64 / radix as f64;
    let mut dout = 0f64;
    for j in (0..n).rev() {
        dout = d1_radix * dout + read!(input, j);
    }
    dout
}

fn inv_newton(
    n: usize,
    radix: i32,
    input: Option<&DgtIntBuffer>,
    inout: &mut DgtIntBuffer,
    tmp1: &mut DgtIntBuffer,
    tmp2: &mut DgtIntBuffer,
    nfft: usize,
    tmp1fft: &mut [f64],
    tmp2fft: &mut [f64],
) -> i32 {
    let shift = (nfft >> 1) + 1;
    let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
    /* ---- tmp1 = inout * (upper) in (half to normal precision) ---- */
    inout.round(n, radix, shift);
    tmp1.mulh(n, radix, Some(inout), input, nfft, tmp1fft, tmp2fft);
    /* ---- tmp2 = 1 - tmp1 ---- */
    tmp2.load_1(n, radix);
    tmp2.sub(n, radix, None, Some(tmp1));
    /* ---- tmp2 -= inout * (lower) in (half precision) ---- */
    tmp1.mulh_use_in1fft(n, radix, tmp1fft, shift, input, nfft, tmp2fft);
    tmp2.sub(n_h, radix, None, Some(tmp1));
    /* ---- get precision ---- */
    let prc = if tmp2.exp == 0 {
        nfft as i32 + 1
    } else {
        -tmp2.exp
    };
    /* ---- tmp2 *= inout (half precision) ---- */
    tmp2.mulh_use_in1fft(n_h, radix, tmp1fft, 0, None, nfft, tmp2fft);
    /* ---- inout += tmp2 ---- */
    inout.add(n, radix, None, Some(tmp2));

    prc
}

fn sqrt_newton(
    n: usize,
    radix: i32,
    input: Option<&DgtIntBuffer>,
    inout: &mut DgtIntBuffer,
    inout_rev: &mut DgtIntBuffer,
    tmp: &mut DgtIntBuffer,
    nfft: usize,
    tmp1fft: &mut [f64],
    tmp2fft: &mut [f64],
    n_tmp1fft: &mut usize,
) -> i32 {
    let (nfft_h, shift) = {
        let tmp = nfft >> 1;
        if tmp < 2 {
            (2, tmp + 1)
        } else {
            (tmp, tmp + 1)
        }
    };
    let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
    /* ---- tmp = inout_rev^2 (1/4 to half precision) ---- */
    inout_rev.round(n_h, radix, (nfft_h >> 1) + 1);
    if *n_tmp1fft != nfft_h {
        tmp.squh(n_h, radix, Some(inout_rev), nfft_h, tmp1fft);
    } else {
        tmp.squh_use_in1fft(n_h, radix, tmp1fft, nfft_h);
    }
    /* ---- tmp = inout_rev - inout * tmp (half precision) ---- */
    inout.round(n, radix, shift);
    tmp.mulh(n_h, radix, Some(inout), None, nfft, tmp1fft, tmp2fft);
    tmp.sub(n_h, radix, Some(inout_rev), None);
    /* ---- inout_rev += tmp ---- */
    inout_rev.add(n_h, radix, None, Some(tmp));
    /* ---- tmp = in - inout^2 (half to normal precision) ---- */
    tmp.squh_use_in1fft(n, radix, tmp1fft, nfft);
    tmp.sub(n, radix, input, None);
    /* ---- get precision ---- */
    let (_insgn, inexp) = match input {
        Some(r) => (r.sign, r.exp),
        None => (inout.sign, inout.exp),
    };
    macro_rules! read {
        ($src: expr, $idx: expr) => {
            if let Some(r) = $src {
                r[$idx]
            } else {
                inout.digits[$idx]
            }
        };
    }
    let indigits = input.map(|r| &*r.digits);
    let mut prc = inexp - tmp.exp;
    if read!(indigits, 0) > tmp.digits[0] {
        prc += 1;
    }
    if tmp.sign == 0 {
        prc = nfft as i32 + 1;
    }
    /* ---- tmp = tmp * inout_rev / 2 (half precision) ---- */
    inout_rev.round(n_h, radix, shift);
    tmp.mulh(n_h, radix, Some(inout_rev), None, nfft, tmp1fft, tmp2fft);
    *n_tmp1fft = nfft;
    tmp.idiv_2(n_h, radix, None);
    /* ---- inout += tmp ---- */
    inout.add(n, radix, None, Some(tmp));
    prc
}

fn invisqrt_newton(
    n: usize,
    radix: i32,
    input: i32,
    inout: &mut DgtIntBuffer,
    tmp1: &mut DgtIntBuffer,
    tmp2: &mut DgtIntBuffer,
    nfft: usize,
    tmp1fft: &mut [f64],
    tmp2fft: &mut [f64],
) -> i32 {
    let shift = (nfft >> 1) + 1;
    let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
    /* ---- tmp1 = in * inout^2 (half to normal precision) ---- */
    inout.round(n, radix, shift);
    tmp1.squh_save_infft(n, radix, Some(inout), nfft, tmp1fft, tmp2fft);
    tmp1.imul(n, radix, None, input);
    /* ---- tmp2 = 1 - tmp1 ---- */
    tmp2.load_1(n, radix);
    tmp2.sub(n, radix, None, Some(tmp1));
    /* ---- get precision ---- */
    let prc = if tmp2.sign == 0 {
        nfft as i32 + 1
    } else {
        -tmp2.exp
    };
    /* ---- tmp2 *= inout / 2 (half precision) ---- */
    tmp2.mulh_use_in1fft(n_h, radix, tmp1fft, 0, None, nfft, tmp2fft);
    tmp2.idiv_2(n_h, radix, None);
    /* ---- inout += tmp2 ---- */
    inout.add(n, radix, None, Some(tmp2));
    prc
}
