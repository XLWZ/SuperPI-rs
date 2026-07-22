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

use super::DgtInt;
use super::DgtIntBuffer;

use crate::{fftsg};

impl DgtIntBuffer {
    pub fn mul(
        &mut self,
        n: usize,
        radix: i32,
        in1: Option<&Self>,
        in2: Option<&Self>,
        tmp: &mut Self,
        nfft: usize,
        tmp1fft: &mut [f64],
        tmp2fft: &mut [f64],
        tmp3fft: &mut [f64],
    ) {
        let (sgn1, exp1) = match in1 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let (sgn2, exp2) = match in2 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let digits1 = in1.map(|r| &*r.digits);
        let digits2 = in2.map(|r| &*r.digits);

        macro_rules! read {
            ($src:expr, $idx:expr) => {
                if let Some(s) = $src {
                    s[$idx] as i32
                } else {
                    self.digits[$idx] as i32
                }
            };
        }

        let mut shift = (nfft >> 1) + 1;
        while n > shift {
            if read!(digits1, shift) + read!(digits2, shift) != 0 {
                break;
            }
            shift += 1;
        }
        let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
        /* ---- tmp3fft = (upper) in1 * (lower) in2 ---- */
        mul_i2d(
            n,
            radix,
            nfft,
            0,
            sgn1,
            exp1,
            digits1,
            tmp1fft,
            &self.digits,
        );
        mul_i2d(
            n,
            radix,
            nfft,
            shift,
            sgn2,
            exp2,
            digits2,
            tmp3fft,
            &self.digits,
        );
        mul_cmul_nt_out(nfft, tmp1fft, tmp3fft);
        /* ---- tmp = (upper) in1 * (upper) in2 ---- */
        mul_i2d(
            n,
            radix,
            nfft,
            0,
            sgn2,
            exp2,
            digits2,
            tmp2fft,
            &self.digits,
        );
        mul_cmul_nt_d2(nfft, tmp2fft, tmp1fft);
        mul_d2i(n, radix, nfft, tmp1fft, tmp);
        /* ---- tmp3fft += (upper) in2 * (lower) in1 ---- */
        mul_i2d(
            n,
            radix,
            nfft,
            shift,
            sgn1,
            exp1,
            digits1,
            tmp1fft,
            &self.digits,
        );
        mul_cmul_nt_d1_add(nfft, tmp2fft, tmp1fft, tmp3fft);
        /* ---- out = tmp + tmp3fft ---- */
        mul_d2i(n_h, radix, nfft, tmp3fft, self);
        self.add(n, radix, None, Some(tmp));
    }

    pub fn _squ(
        &mut self,
        n: usize,
        radix: i32,
        input: Option<&Self>,
        tmp: &mut Self,
        nfft: usize,
        tmp1fft: &mut [f64],
        tmp2fft: &mut [f64],
    ) {
        let (insgn, inexp) = match input {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let indigits = input.map(|r| &*r.digits);
        macro_rules! read {
            ($src: expr, $idx: expr) => {
                if let Some(s) = $src {
                    s[$idx] as i32
                } else {
                    self.digits[$idx] as i32
                }
            };
        }

        let mut shift = (nfft >> 1) + 1;
        while n > shift {
            if read!(indigits, shift) != 0 {
                break;
            }
            shift += 1;
        }
        let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
        /* ---- tmp = 2 * (upper) in * (lower) in ---- */
        mul_i2d(
            n,
            radix,
            nfft,
            0,
            insgn,
            inexp,
            indigits,
            tmp1fft,
            &self.digits,
        );
        mul_i2d(
            n,
            radix,
            nfft,
            shift,
            insgn,
            inexp,
            indigits,
            tmp2fft,
            &self.digits,
        );
        mul_cmul(nfft, tmp1fft, tmp2fft);
        mul_d2i(n_h, radix, nfft, tmp2fft, tmp);
        tmp.add(n_h, radix, None, None);
        /* ---- out = tmp + ((upper) in)^2 ---- */
        mul_csqu_nt_d1(nfft, tmp1fft);
        mul_d2i(n, radix, nfft, tmp1fft, self);
        self.add(n, radix, None, Some(tmp));
    }

    pub fn mulhf(
        &mut self,
        n: usize,
        radix: i32,
        in1: Option<&Self>,
        in2: Option<&Self>,
        tmp: &mut Self,
        nfft: usize,
        in1fft: &mut [f64],
        tmpfft: &mut [f64],
    ) {
        let (sgn1, exp1) = match in1 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let (sgn2, exp2) = match in2 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let digits1 = in1.map(|r| &*r.digits);
        let digits2 = in2.map(|r| &*r.digits);
        macro_rules! read {
            ($src:expr, $idx:expr) => {
                if let Some(r) = $src {
                    r[$idx] as i32
                } else {
                    self.digits[$idx] as i32
                }
            };
        }

        let mut shift = (nfft >> 1) + 1;
        while n > shift {
            if read!(digits2, shift) != 0 {
                break;
            }
            shift += 1;
        }
        let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
        /* ---- tmp = (upper) in1 * (upper) in2 ---- */
        mul_i2d(n, radix, nfft, 0, sgn1, exp1, digits1, in1fft, &self.digits);
        mul_i2d(n, radix, nfft, 0, sgn2, exp2, digits2, tmpfft, &self.digits);
        mul_cmul(nfft, in1fft, tmpfft);
        mul_d2i(n, radix, nfft, tmpfft, tmp);
        /* ---- out = tmp + (upper) in1 * (lower) in2 ---- */
        mul_i2d(
            n,
            radix,
            nfft,
            shift,
            sgn2,
            exp2,
            digits2,
            tmpfft,
            &self.digits,
        );
        mul_cmul_nt_d1(nfft, in1fft, tmpfft);
        mul_d2i(n_h, radix, nfft, tmpfft, self);
        self.add(n, radix, None, Some(tmp));
    }

    pub fn _mulhf_use_in1fft(
        &mut self,
        n: usize,
        radix: i32,
        in1fft: &mut [f64],
        in2: Option<&Self>,
        tmp: &mut Self,
        nfft: usize,
        tmpfft: &mut [f64],
    ) {
        let (sgn2, exp2) = match in2 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let digits2 = in2.map(|r| &*r.digits);
        macro_rules! read {
            ($src:expr, $idx:expr) => {
                if let Some(r) = $src {
                    r[$idx] as i32
                } else {
                    self.digits[$idx] as i32
                }
            };
        }

        let mut shift = (nfft >> 1) + 1;
        while n > shift {
            if read!(digits2, shift) != 0 {
                break;
            }
            shift += 1;
        }
        let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
        /* ---- tmp = (upper) in1fft * (upper) in2 ---- */
        mul_i2d(n, radix, nfft, 0, sgn2, exp2, digits2, tmpfft, &self.digits);
        mul_cmul_nt_d1(nfft, in1fft, tmpfft);
        mul_d2i(n, radix, nfft, tmpfft, tmp);
        /* ---- out = tmp + (upper) in1 * (lower) in2 ---- */
        mul_i2d(
            n,
            radix,
            nfft,
            shift,
            sgn2,
            exp2,
            digits2,
            tmpfft,
            &self.digits,
        );
        mul_cmul_nt_d1(nfft, in1fft, tmpfft);
        mul_d2i(n_h, radix, nfft, tmpfft, self);
        self.add(n, radix, None, Some(tmp));
    }

    pub fn squhf_use_infft(
        &mut self,
        n: usize,
        radix: i32,
        infft: &mut [f64],
        input: Option<&Self>,
        tmp: &mut Self,
        nfft: usize,
        tmpfft: &mut [f64],
    ) {
        let (insgn, inexp) = match input {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let indigits = input.map(|r| &*r.digits);
        macro_rules! read {
            ($src: expr, $idx: expr) => {
                if let Some(r) = $src {
                    r[$idx] as i32
                } else {
                    self.digits[$idx] as i32
                }
            };
        }

        let mut shift = (nfft >> 1) + 1;
        while n > shift {
            if read!(indigits, shift) != 0 {
                break;
            }
            shift += 1;
        }
        let n_h = (n / 2 + 1).max(n.saturating_sub(shift));
        /* ---- tmp = (upper) infft * (lower) in ---- */
        mul_i2d(
            n,
            radix,
            nfft,
            shift,
            insgn,
            inexp,
            indigits,
            tmpfft,
            &self.digits,
        );
        mul_cmul_nt_d1(nfft, infft, tmpfft);
        mul_d2i(n_h, radix, nfft, tmpfft, tmp);
        /* ---- out = tmp + ((upper) infft)^2 ---- */
        mul_csqu_nt_d1(nfft, infft);
        mul_d2i(n, radix, nfft, infft, self);
        self.add(n, radix, None, Some(tmp));
    }

    pub fn mulh(
        &mut self,
        n: usize,
        radix: i32,
        in1: Option<&Self>,
        in2: Option<&Self>,
        nfft: usize,
        in1fft: &mut [f64],
        outfft: &mut [f64],
    ) {
        let (sgn1, exp1) = match in1 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let (sgn2, exp2) = match in2 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let digits1 = in1.map(|r| &*r.digits);
        let digits2 = in2.map(|r| &*r.digits);

        mul_i2d(n, radix, nfft, 0, sgn1, exp1, digits1, in1fft, &self.digits);
        mul_i2d(n, radix, nfft, 0, sgn2, exp2, digits2, outfft, &self.digits);
        mul_cmul(nfft, in1fft, outfft);
        mul_d2i(n, radix, nfft, outfft, self);
    }

    pub fn mulh_use_in1fft(
        &mut self,
        n: usize,
        radix: i32,
        in1fft: &mut [f64],
        mut shift: usize,
        in2: Option<&Self>,
        nfft: usize,
        outfft: &mut [f64],
    ) {
        let (sgn2, exp2) = match in2 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let digits2 = in2.map(|r| &*r.digits);
        macro_rules! read {
            ($src: expr, $idx: expr) => {
                if let Some(r) = $src {
                    r[$idx] as i32
                } else {
                    self.digits[$idx] as i32
                }
            };
        }

        while n > shift {
            if read!(digits2, shift) != 0 {
                break;
            }
            shift += 1;
        }
        mul_i2d(
            n,
            radix,
            nfft,
            shift,
            sgn2,
            exp2,
            digits2,
            outfft,
            &self.digits,
        );
        mul_cmul_nt_d1(nfft, in1fft, outfft);
        mul_d2i(n, radix, nfft, outfft, self);
    }

    pub fn squh(
        &mut self,
        n: usize,
        radix: i32,
        input: Option<&Self>,
        nfft: usize,
        outfft: &mut [f64],
    ) {
        let (insgn, inexp) = match input {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let indigits = input.map(|r| &*r.digits);

        mul_i2d(
            n,
            radix,
            nfft,
            0,
            insgn,
            inexp,
            indigits,
            outfft,
            &self.digits,
        );
        mul_csqu(nfft, outfft);
        mul_d2i(n, radix, nfft, outfft, self);
    }

    pub fn squh_save_infft(
        &mut self,
        n: usize,
        radix: i32,
        input: Option<&Self>,
        nfft: usize,
        infft: &mut [f64],
        outfft: &mut [f64],
    ) {
        let (insgn, inexp) = match input {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let indigits = input.map(|r| &*r.digits);

        mul_i2d(
            n,
            radix,
            nfft,
            0,
            insgn,
            inexp,
            indigits,
            infft,
            &self.digits,
        );
        mul_csqu_save_d1(nfft, infft, outfft);
        mul_d2i(n, radix, nfft, outfft, self);
    }

    pub fn squh_use_in1fft(&mut self, n: usize, radix: i32, inoutfft: &mut [f64], nfft: usize) {
        mul_csqu_nt_d1(nfft, inoutfft);
        mul_d2i(n, radix, nfft, inoutfft, self);
    }
}

pub fn mul_radix_test(n: usize, radix: i32, nfft: usize, tmpfft: &mut [f64]) -> f64 {
    let ndata = ((nfft >> 1) + 1).min(n);
    tmpfft[nfft + 1] = (radix - 1) as f64;
    tmpfft[ndata + 1..=nfft].fill(0f64);

    let radix_2 = (radix + 1) / 2;
    for elem in tmpfft[3..=ndata].iter_mut().rev() {
        *elem = radix_2 as f64;
    }
    tmpfft[2] = radix as f64;
    tmpfft[1] = (radix - 1) as f64;
    tmpfft[0] = 0f64;
    mul_csqu(nfft, tmpfft);
    2f64 * mul_d2i_test(radix, nfft, tmpfft)
}

fn mul_i2d(
    n: usize,
    radix: i32,
    nfft: usize,
    shift: usize,
    insgn: i8,
    inexp: i32,
    indigits: Option<&[DgtInt]>,
    dout: &mut [f64],
    fallback: &[DgtInt],
) {
    macro_rules! read {
        ($src:expr, $idx:expr) => {
            if let Some(s) = $src {
                s[$idx] as i32
            } else {
                fallback[$idx] as i32
            }
        };
    }

    let (ndata, topdgt) = if n > shift {
        (
            ((nfft >> 1) + 1).min(n.saturating_sub(shift)),
            read!(indigits, shift),
        )
    } else {
        (0, 0)
    };
    dout[nfft + 1] = insgn as f64 * topdgt as f64;
    dout[ndata + 1..=nfft].fill(0f64);
    /* ---- abs(dout[j]) <= radix/2 (to keep FFT precision) ---- */
    if ndata > 1 {
        let radix_2 = radix / 2;
        let mut carry = 0;
        for j in (2..ndata).rev() {
            let x = read!(indigits, j + shift) - carry;
            carry = if x >= radix_2 { -1 } else { 0 };
            dout[j + 1] = (x - (radix & carry)) as f64;
        }
        dout[2] = (read!(indigits, shift + 1) - carry) as f64;
    }
    dout[1] = topdgt as f64;
    dout[0] = (inexp - shift as i32) as f64;
}

fn mul_cmul(nfft: usize, d1: &mut [f64], d2: &mut [f64]) {
    fftsg::cdft(nfft, 1, &mut d1[1..]);
    fftsg::cdft(nfft, 1, &mut d2[1..]);
    d2[0] += d1[0];
    let xr = d1[1] * d2[1] + d1[2] * d2[2];
    let xi = d1[1] * d2[2] + d1[2] * d2[1];
    d2[1] = xr;
    d2[2] = xi;
    if nfft > 2 {
        mul_rcmul(nfft, &mut d1[1..], &mut d2[1..]);
    }
    d2[nfft + 1] *= d1[nfft + 1];
    fftsg::cdft(nfft, -1, &mut d2[1..]);
}

fn mul_cmul_nt_d1(nfft: usize, d1: &mut [f64], d2: &mut [f64]) {
    fftsg::cdft(nfft, 1, &mut d2[1..]);
    d2[0] += d1[0];
    let xr = d1[1] * d2[1] + d1[2] * d2[2];
    let xi = d1[1] * d2[2] + d1[2] * d2[1];
    d2[1] = xr;
    d2[2] = xi;
    if nfft > 2 {
        mul_rcmul_nt_in1(nfft, &mut d1[1..], &mut d2[1..]);
    }
    d2[nfft + 1] *= d1[nfft + 1];
    fftsg::cdft(nfft, -1, &mut d2[1..]);
}

fn mul_cmul_nt_d2(nfft: usize, d1: &mut [f64], d2: &mut [f64]) {
    fftsg::cdft(nfft, 1, &mut d1[1..]);
    d2[0] += d1[0];
    let xr = d1[1] * d2[1] + d1[2] * d2[2];
    let xi = d1[1] * d2[2] + d1[2] * d2[1];
    d2[1] = xr;
    d2[2] = xi;
    if nfft > 2 {
        mul_rcmul_nt_in2(nfft, &mut d1[1..], &mut d2[1..]);
    }
    d2[nfft + 1] *= d1[nfft + 1];
    fftsg::cdft(nfft, -1, &mut d2[1..]);
}

fn mul_cmul_nt_out(nfft: usize, d1: &mut [f64], d2: &mut [f64]) {
    fftsg::cdft(nfft, 1, &mut d1[1..]);
    fftsg::cdft(nfft, 1, &mut d2[1..]);
    d2[0] += d1[0];
    let xr = d1[1] * d2[1] + d1[2] * d2[2];
    let xi = d1[1] * d2[2] + d1[2] * d2[1];
    d2[1] = xr;
    d2[2] = xi;
    if nfft > 2 {
        mul_rcmul_nt_out(nfft, &mut d1[1..], &mut d2[1..]);
    }
    d2[nfft + 1] *= d1[nfft + 1];
}

fn mul_cmul_nt_d1_add(nfft: usize, d1: &[f64], d2: &mut [f64], d3: &mut [f64]) {
    fftsg::cdft(nfft, 1, &mut d2[1..]);
    let xr = d1[1] * d2[1] + d1[2] * d2[2];
    let xi = d1[1] * d2[2] + d1[2] * d2[1];
    d3[1] += xr;
    d3[2] += xi;
    if nfft > 2 {
        mul_rcmul_nt_in1_add(nfft, &d1[1..], &d2[1..], &mut d3[1..]);
    }
    d3[nfft + 1] += d1[nfft + 1] * d2[nfft + 1];
    fftsg::cdft(nfft, -1, &mut d3[1..]);
}

fn mul_csqu(nfft: usize, d1: &mut [f64]) {
    fftsg::cdft(nfft, 1, &mut d1[1..]);
    d1[0] *= 2f64;
    let xr = d1[1] * d1[1] + d1[2] * d1[2];
    let xi = 2f64 * d1[1] * d1[2];
    d1[1] = xr;
    d1[2] = xi;
    if nfft > 2 {
        mul_rcsqu(nfft, &mut d1[1..]);
    }
    d1[nfft + 1] *= d1[nfft + 1];
    fftsg::cdft(nfft, -1, &mut d1[1..]);
}

fn mul_csqu_save_d1(nfft: usize, d1: &mut [f64], d2: &mut [f64]) {
    fftsg::cdft(nfft, 1, &mut d1[1..]);
    d2[0] = 2f64 * d1[0];
    let xr = d1[1] * d1[1] + d1[2] * d1[2];
    let xi = 2f64 * d1[1] * d1[2];
    d2[1] = xr;
    d2[2] = xi;
    if nfft > 2 {
        mul_rcsqu_save(nfft, &mut d1[1..], &mut d2[1..]);
    }
    d2[nfft + 1] = d1[nfft + 1] * d1[nfft + 1];
    fftsg::cdft(nfft, -1, &mut d2[1..]);
}

fn mul_csqu_nt_d1(nfft: usize, d1: &mut [f64]) {
    d1[0] *= 2f64;
    let xr = d1[1] * d1[1] + d1[2] * d1[2];
    let xi = 2f64 * d1[1] * d1[2];
    d1[1] = xr;
    d1[2] = xi;
    if nfft > 2 {
        mul_rcsqu_nt_in(nfft, &mut d1[1..]);
    }
    d1[nfft + 1] *= d1[nfft + 1];
    fftsg::cdft(nfft, -1, &mut d1[1..]);
}

fn mul_d2i(n: usize, radix: i32, nfft: usize, din: &mut [f64], out: &mut DgtIntBuffer) {
    let scale = 2f64 / nfft as f64;
    let d1_radix = 1f64 / radix as f64;
    let d1_radix2 = d1_radix * d1_radix;
    let topdgt = din[nfft + 1];
    let mut x = topdgt.abs();
    let mut shift = if x + 0.5 >= (radix as f64) { 1 } else { 0 };
    /* ---- correction of cyclic convolution of din[1] ---- */
    x *= nfft as f64 * 0.5;
    din[nfft + 1] = din[1] - x;
    din[1] = x;
    /* ---- output of digits ---- */
    let ndata = if n > nfft + 1 + shift {
        let tmp = nfft + 1 + shift;
        out.digits[tmp..n].fill(0);
        tmp
    } else {
        n
    };
    x = 0f64;
    let mut pow_radix = 1f64;
    for elem in din[ndata + 1 - shift..=nfft + 1].iter() {
        x += pow_radix * *elem;
        pow_radix *= d1_radix;
        if pow_radix < f64::EPSILON {
            break;
        }
    }
    x = d1_radix2 * (scale * x + 0.5);
    let mut carry2 = x as i32 - 1;
    let mut carry = (radix as f64 * (x - carry2 as f64) + 0.5) as i32;
    for j in (2..=ndata).rev() {
        x = d1_radix2 * (scale * din[j - shift] + carry as f64 + 0.5);
        carry = carry2;
        carry2 = x as i32 - 1;
        x = radix as f64 * (x - carry2 as f64);
        let carry1 = x as i32;
        out.digits[j - 1] = (radix as f64 * (x - carry1 as f64)) as DgtInt;
        carry += carry1;
    }
    x = carry as f64 + radix as f64 * carry2 as f64 + 0.5;
    if shift == 0 {
        x += scale * din[1];
    }
    carry = (d1_radix * x) as i32;
    out.digits[0] = (x - radix as f64 * carry as f64) as DgtInt;
    if carry > 0 {
        out.digits.copy_within(0..n - 1, 1);
        out.digits[0] = carry as DgtInt;
        shift += 1;
    }
    /* ---- output of exp, sgn ---- */
    x = din[0] + shift as f64 + 0.5;
    let shift = x as i32 - 1;
    out.exp = shift + (x - shift as f64) as i32;
    out.sign = if topdgt > 0.5 { 1 } else { -1 };
    if out.digits[0] == 0 {
        out.sign = 0;
        out.exp = 0;
    }
}

fn mul_d2i_test(radix: i32, nfft: usize, din: &mut [f64]) -> f64 {
    let scale = 2f64 / nfft as f64;
    let d1_radix = 1f64 / radix as f64;
    let d1_radix2 = d1_radix * d1_radix;
    /* ---- correction of cyclic convolution of din[1] ---- */
    let mut x = (din[nfft + 1] * nfft as f64 * 0.5).abs();
    din[nfft + 1] = din[1] - x;
    /* ---- check of digits ---- */
    let mut err = 0f64;
    let mut carry = 0;
    let mut carry2 = 0;
    for elem in din[2..=nfft + 1].iter().rev() {
        x = d1_radix2 * (scale * *elem + carry as f64 + 0.5);
        carry = carry2;
        carry2 = x as i32 - 1;
        x = radix as f64 * (x - carry2 as f64);
        let carry1 = x as i32;
        x = radix as f64 * (x - carry1 as f64);
        carry += carry1;
        x = x - 0.5 - x.trunc();
        if x.abs() > err {
            err = x.abs();
        }
    }
    err
}

use std::f64::consts::FRAC_PI_2;
const RDFT_LOOP_DIV: usize = 64;

fn mul_rcmul(n: usize, a: &mut [f64], b: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    let mut yr = b[i];
    let mut yi = b[i + 1];
    b[i] = xr * yr - xi * yi;
    b[i + 1] = xr * yi + xi * yr;
    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- transform CFFT data a[] into RFFT data ---- */
            xr = a[j] - a[k];
            xi = a[j + 1] + a[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            let ajr = a[j] - yr;
            let aji = a[j + 1] - yi;
            let akr = a[k] + yr;
            let aki = a[k + 1] - yi;
            a[j] = ajr;
            a[j + 1] = aji;
            a[k] = akr;
            a[k + 1] = aki;
            /* ---- transform CFFT data b[] into RFFT data ---- */
            xr = b[j] - b[k];
            xi = b[j + 1] + b[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            xr = b[j] - yr;
            xi = b[j + 1] - yi;
            yr = b[k] + yr;
            yi = b[k + 1] - yi;
            /* ---- cmul ---- */
            let bjr = ajr * xr - aji * xi;
            let bji = ajr * xi + aji * xr;
            let bkr = akr * yr - aki * yi;
            let bki = akr * yi + aki * yr;
            /* ---- transform RFFT data bxx into CFFT data ---- */
            xr = bjr - bkr;
            xi = bji + bki;
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            b[j] = bjr - yr;
            b[j + 1] = bji - yi;
            b[k] = bkr + yr;
            b[k + 1] = bki - yi;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}

fn mul_rcmul_nt_in1(n: usize, a: &mut [f64], b: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    let mut yr = b[i];
    let mut yi = b[i + 1];
    b[i] = xr * yr - xi * yi;
    b[i + 1] = xr * yi + xi * yr;

    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- transform CFFT data b[] into RFFT data ---- */
            xr = b[j] - b[k];
            xi = b[j + 1] + b[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            xr = b[j] - yr;
            xi = b[j + 1] - yi;
            yr = b[k] + yr;
            yi = b[k + 1] - yi;
            /* ---- cmul ---- */
            let bjr = a[j] * xr - a[j + 1] * xi;
            let bji = a[j] * xi + a[j + 1] * xr;
            let bkr = a[k] * yr - a[k + 1] * yi;
            let bki = a[k] * yi + a[k + 1] * yr;
            /* ---- transform RFFT data bxx into CFFT data ---- */
            xr = bjr - bkr;
            xi = bji + bki;
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            b[j] = bjr - yr;
            b[j + 1] = bji - yi;
            b[k] = bkr + yr;
            b[k + 1] = bki - yi;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}

fn mul_rcmul_nt_in2(n: usize, a: &mut [f64], b: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    let mut yr = b[i];
    let mut yi = b[i + 1];
    b[i] = xr * yr - xi * yi;
    b[i + 1] = xr * yi + xi * yr;
    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- transform CFFT data a[] into RFFT data ---- */
            xr = a[j] - a[k];
            xi = a[j + 1] + a[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            xr = a[j] - yr;
            xi = a[j + 1] - yi;
            yr = a[k] + yr;
            yi = a[k + 1] - yi;
            a[j] = xr;
            a[j + 1] = xi;
            a[k] = yr;
            a[k + 1] = yi;
            /* ---- cmul ---- */
            let bjr = b[j] * xr - b[j + 1] * xi;
            let bji = b[j] * xi + b[j + 1] * xr;
            let bkr = b[k] * yr - b[k + 1] * yi;
            let bki = b[k] * yi + b[k + 1] * yr;
            /* ---- transform RFFT data bxx into CFFT data ---- */
            xr = bjr - bkr;
            xi = bji + bki;
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            b[j] = bjr - yr;
            b[j + 1] = bji - yi;
            b[k] = bkr + yr;
            b[k + 1] = bki - yi;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}

fn mul_rcmul_nt_out(n: usize, a: &mut [f64], b: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = f64::cos(ec);
    let mut wdr = f64::sin(ec);
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    let mut yr = b[i];
    let mut yi = b[i + 1];
    b[i] = xr * yr - xi * yi;
    b[i + 1] = xr * yi + xi * yr;

    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- transform CFFT data a[] into RFFT data ---- */
            xr = a[j] - a[k];
            xi = a[j + 1] + a[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            let ajr = a[j] - yr;
            let aji = a[j + 1] - yi;
            let akr = a[k] + yr;
            let aki = a[k + 1] - yi;
            a[j] = ajr;
            a[j + 1] = aji;
            a[k] = akr;
            a[k + 1] = aki;
            /* ---- transform CFFT data b[] into RFFT data ---- */
            xr = b[j] - b[k];
            xi = b[j + 1] + b[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            xr = b[j] - yr;
            xi = b[j + 1] - yi;
            yr = b[k] + yr;
            yi = b[k + 1] - yi;
            /* ---- cmul ---- */
            b[j] = ajr * xr - aji * xi;
            b[j + 1] = ajr * xi + aji * xr;
            b[k] = akr * yr - aki * yi;
            b[k + 1] = akr * yi + aki * yr;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}

fn mul_rcmul_nt_in1_add(n: usize, a: &[f64], b: &[f64], badd: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = f64::cos(ec);
    let mut wdr = f64::sin(ec);
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    let mut yr = b[i];
    let mut yi = b[i + 1];
    badd[i] += xr * yr - xi * yi;
    badd[i + 1] += xr * yi + xi * yr;

    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- transform CFFT data b[] into RFFT data ---- */
            xr = b[j] - b[k];
            xi = b[j + 1] + b[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            xr = b[j] - yr;
            xi = b[j + 1] - yi;
            yr = b[k] + yr;
            yi = b[k + 1] - yi;
            /* ---- cmul + add ---- */
            let bjr = badd[j] + (a[j] * xr - a[j + 1] * xi);
            let bji = badd[j + 1] + (a[j] * xi + a[j + 1] * xr);
            let bkr = badd[k] + (a[k] * yr - a[k + 1] * yi);
            let bki = badd[k + 1] + (a[k] * yi + a[k + 1] * yr);
            /* ---- transform RFFT data bxx into CFFT data ---- */
            xr = bjr - bkr;
            xi = bji + bki;
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            badd[j] = bjr - yr;
            badd[j + 1] = bji - yi;
            badd[k] = bkr + yr;
            badd[k + 1] = bki - yi;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}

fn mul_rcsqu(n: usize, a: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    a[i] = xr * xr - xi * xi;
    a[i + 1] = 2f64 * xr * xi;
    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- transform CFFT data a[] into RFFT data ---- */
            xr = a[j] - a[k];
            xi = a[j + 1] + a[k + 1];
            let mut yr = wkr * xr - wki * xi;
            let mut yi = wkr * xi + wki * xr;
            xr = a[j] - yr;
            xi = a[j + 1] - yi;
            yr = a[k] + yr;
            yi = a[k + 1] - yi;
            /* ---- csqu ---- */
            let ajr = xr * xr - xi * xi;
            let aji = 2f64 * xr * xi;
            let akr = yr * yr - yi * yi;
            let aki = 2f64 * yr * yi;
            /* ---- transform RFFT data axx into CFFT data ---- */
            xr = ajr - akr;
            xi = aji + aki;
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            a[j] = ajr - yr;
            a[j + 1] = aji - yi;
            a[k] = akr + yr;
            a[k + 1] = aki - yi;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}

fn mul_rcsqu_save(n: usize, a: &mut [f64], b: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    b[i] = xr * xr - xi * xi;
    b[i + 1] = 2f64 * xr * xi;
    let mut yr;
    let mut yi;

    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- transform CFFT data a[] into RFFT data ---- */
            xr = a[j] - a[k];
            xi = a[j + 1] + a[k + 1];
            yr = wkr * xr - wki * xi;
            yi = wkr * xi + wki * xr;
            xr = a[j] - yr;
            xi = a[j + 1] - yi;
            yr = a[k] + yr;
            yi = a[k + 1] - yi;
            a[j] = xr;
            a[j + 1] = xi;
            a[k] = yr;
            a[k + 1] = yi;
            /* ---- csqu ---- */
            let ajr = xr * xr - xi * xi;
            let aji = 2f64 * xr * xi;
            let akr = yr * yr - yi * yi;
            let aki = 2f64 * yr * yi;
            /* ---- transform RFFT data axx into CFFT data ---- */
            xr = ajr - akr;
            xi = aji + aki;
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            b[j] = ajr - yr;
            b[j + 1] = aji - yi;
            b[k] = akr + yr;
            b[k + 1] = aki - yi;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}

fn mul_rcsqu_nt_in(n: usize, a: &mut [f64]) {
    let ec = 2f64 * FRAC_PI_2 / n as f64;
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1f64 - 2f64 * wdr;
    let w1i = 2f64 * wdi;
    let ss = 2f64 * w1i;
    let mut i = n >> 1;
    let mut xr = a[i];
    let mut xi = a[i + 1];
    a[i] = xr * xr - xi * xi;
    a[i + 1] = 2f64 * xr * xi;
    let mut yr;
    let mut yi;

    loop {
        let i0 = i.saturating_sub(4 * RDFT_LOOP_DIV).max(2);
        for j in (i0..=i - 2).rev().step_by(2) {
            let k = n - j;
            xr = wkr + ss * wdi;
            xi = wki + ss * (0.5 - wdr);
            wkr = wdr;
            wki = wdi;
            wdr = xr;
            wdi = xi;
            /* ---- csqu ---- */
            xr = a[j];
            xi = a[j + 1];
            yr = a[k];
            yi = a[k + 1];
            let ajr = xr * xr - xi * xi;
            let aji = 2f64 * xr * xi;
            let akr = yr * yr - yi * yi;
            let aki = 2f64 * yr * yi;
            /* ---- transform RFFT data axx into CFFT data ---- */
            xr = ajr - akr;
            xi = aji + aki;
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            a[j] = ajr - yr;
            a[j + 1] = aji - yi;
            a[k] = akr + yr;
            a[k + 1] = aki - yi;
        }
        if i0 == 2 {
            break;
        }
        wkr = 0.5 * f64::sin(ec * i0 as f64);
        wki = 0.5 * f64::cos(ec * i0 as f64);
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
}
