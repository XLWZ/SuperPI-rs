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

use std::{f64::consts::FRAC_PI_2, iter::successors};

pub fn cdft(n: usize, isgn: i32, a: &mut [f64]) {
    if isgn >= 0 {
        cftfsub(n, a);
    } else {
        cftbsub(n, a);
    }
}

pub fn rdft(n: usize, isgn: i32, a: &mut [f64]) {
    if isgn >= 0 {
        if n > 4 {
            cftfsub(n, a);
            rftfsub(n, a);
        } else if n == 4 {
            cftfsub(n, a);
        }
        let xi = a[0] - a[1];
        a[0] += a[1];
        a[1] = xi;
    } else {
        a[1] = 0.5 * (a[0] - a[1]);
        a[0] -= a[1];
        if n > 4 {
            rftbsub(n, a);
            cftbsub(n, a);
        } else if n == 4 {
            cftbsub(n, a);
        }
    }
}

pub fn ddct(n: usize, isgn: i32, a: &mut [f64]) {
    if isgn < 0 {
        let xr = a[n - 1];
        if n >= 4 {
            let mut j = n - 2;
            while j >= 2 {
                a[j + 1] = a[j] - a[j - 1];
                a[j] += a[j - 1];

                j -= 2;
            }
        }
        a[1] = a[0] - xr;
        a[0] += xr;
        if n > 4 {
            rftbsub(n, a);
            cftbsub(n, a);
        } else if n == 4 {
            cftbsub(n, a);
        }
    }
    if n > 4 {
        dctsub(n, a);
    } else {
        dctsub4(n, a);
    }
    if isgn >= 0 {
        if n > 4 {
            cftfsub(n, a);
            rftfsub(n, a);
        } else if n == 4 {
            cftfsub(n, a);
        }
        let xr = a[0] - a[1];
        a[0] += a[1];

        for j in (2..n).step_by(2) {
            a[j - 1] = a[j] - a[j + 1];
            a[j] += a[j + 1];
        }
        a[n - 1] = xr;
    }
}

pub fn ddst(n: usize, isgn: i32, a: &mut [f64]) {
    if isgn < 0 {
        let xr = a[n - 1];
        if n >= 4 {
            let mut j = n - 2;
            while j >= 2 {
                a[j + 1] = -a[j] - a[j - 1];
                a[j] -= a[j - 1];

                j -= 2;
            }
        }
        a[1] = a[0] + xr;
        a[0] -= xr;

        if n > 4 {
            rftbsub(n, a);
            cftbsub(n, a);
        } else if n == 4 {
            cftbsub(n, a);
        }
    }
    if n > 4 {
        dstsub(n, a);
    } else {
        dstsub4(n, a);
    }
    if isgn >= 0 {
        if n > 4 {
            cftfsub(n, a);
            rftfsub(n, a);
        } else if n == 4 {
            cftfsub(n, a);
        }
        let xr = a[0] - a[1];
        a[0] += a[1];

        for j in (2..n).step_by(2) {
            a[j - 1] = -a[j] - a[j + 1];
            a[j] -= a[j + 1];
        }
        a[n - 1] = -xr;
    }
}

pub fn dfct(n: usize, a: &mut [f64]) {
    let mut m = n >> 1;

    for j in 0..m {
        let k = n - j;
        let xr = a[j] + a[k];
        a[j] -= a[k];
        a[k] = xr;
    }
    let mut an = a[n];
    while m >= 2 {
        ddct(m, 1, a);
        bitrv1(m, a);
        let mh = m >> 1;
        let xi = a[m];
        a[m] = a[0];
        a[0] = an - xi;
        an += xi;
        for j in 1..mh {
            let k = m - j;
            let xr = a[m + k];
            let xi = a[m + j];
            let yr = a[j];
            let yi = a[k];
            a[m + j] = yr;
            a[m + k] = yi;
            a[j] = xr - xi;
            a[k] = xr + xi;
        }
        let xr = a[mh];
        a[mh] = a[m + mh];
        a[m + mh] = xr;
        m = mh;
    }
    let xi = a[1];
    a[1] = a[0];
    a[0] = an + xi;
    a[n] = an - xi;
    bitrv1(n, a);
}

pub fn dfst(n: usize, a: &mut [f64]) {
    let mut m = n >> 1;
    for j in 1..m {
        let k = n - j;
        let xr = a[j] - a[k];
        a[j] += a[k];
        a[k] = xr;
    }
    a[0] = a[m];
    while m >= 2 {
        ddst(m, 1, a);
        bitrv1(m, a);
        let mh = m >> 1;
        for j in 1..mh {
            let k = m - j;
            let xr = a[m + k];
            let xi = a[m + j];
            let yr = a[j];
            let yi = a[k];
            a[m + j] = yr;
            a[m + k] = yi;
            a[j] = xr + xi;
            a[k] = xr - xi;
        }
        a[m] = a[0];
        a[0] = a[m + mh];
        a[m + mh] = a[mh];
        m = mh;
    }
    a[1] = a[0];
    a[0] = 0.;
    bitrv1(n, a);
}

const WR5000: f64 = 0.707106781186547524400844362104849039284835937688; // cos(FRAC_PI_2 * 0.5000)
const WR2500: f64 = 0.923879532511286756128183189396788286822416625863; // cos(FRAC_PI_2 * 0.2500)
const WI2500: f64 = 0.382683432365089771728459984030398866761344562485; // sin(FRAC_PI_2 * 0.2500)
const WR1250: f64 = 0.980785280403230449126182236134239036973933730893; // cos(FRAC_PI_2 * 0.1250)
const WI1250: f64 = 0.195090322016128267848284868477022240927691617751; // sin(FRAC_PI_2 * 0.1250)
const WR3750: f64 = 0.831469612302545237078788377617905756738560811987; // cos(FRAC_PI_2 * 0.3750)
const WI3750: f64 = 0.555570233019602224742830813948532874374937190754; // sin(FRAC_PI_2 * 0.3750)

const CDFT_RECURSIVE_N: usize = 512;
const CDFT_LOOP_DIV: usize = 32;
const RDFT_LOOP_DIV: usize = 64;
const DCST_LOOP_DIV: usize = 64;

fn cftfsub(n: usize, a: &mut [f64]) {
    if n > 32 {
        let m = n >> 2;
        cftmdl1(n, a);

        if n > CDFT_RECURSIVE_N {
            cftrec1(m, &mut a[..m]);
            cftrec2(m, &mut a[m..2 * m]);
            cftrec1(m, &mut a[2 * m..3 * m]);
            cftrec1(m, &mut a[3 * m..n]);
        } else if m > 32 {
            cftexp1(n, a);
        } else {
            cftfx41(n, a);
        }
        bitrv2(n, a);
    } else if n > 8 {
        if n == 32 {
            cftf161(a);
            bitrv216(a);
        } else {
            cftf081(a);
            bitrv208(a);
        }
    } else if n == 8 {
        cftf040(a);
    } else if n == 4 {
        cftx020(a);
    }
}

fn cftbsub(n: usize, a: &mut [f64]) {
    if n > 32 {
        let m = n >> 2;
        cftb1st(n, a);
        if n > CDFT_RECURSIVE_N {
            cftrec1(m, &mut a[..m]);
            cftrec2(m, &mut a[m..2 * m]);
            cftrec1(m, &mut a[2 * m..3 * m]);
            cftrec1(m, &mut a[3 * m..n]);
        } else if m > 32 {
            cftexp1(n, a);
        } else {
            cftfx41(n, a);
        }
        bitrv2conf(n, a);
    } else if n > 8 {
        if n == 32 {
            cftf161(a);
            bitrv216neg(a);
        } else {
            cftf081(a);
            bitrv208neg(a);
        }
    } else if n == 8 {
        cftb040(a);
    } else if n == 4 {
        cftx020(a);
    }
}

fn bitrv2(n: usize, a: &mut [f64]) {
    let mut l = n >> 2;
    let mut m = 2;
    let mut j1;
    let mut k1;
    let mut xr;
    let mut xi;
    let mut yr;
    let mut yi;
    while m < l {
        l >>= 1;
        m <<= 1;
    }
    if m == l {
        let mut j0 = 0;
        for k0 in (0..m).step_by(2) {
            let mut k = k0;
            for j in (j0..(j0 + k0)).step_by(2) {
                xr = a[j];
                xi = a[j + 1];
                yr = a[k];
                yi = a[k + 1];
                a[j] = yr;
                a[j + 1] = yi;
                a[k] = xr;
                a[k + 1] = xi;
                j1 = j + m;
                k1 = k + 2 * m;
                xr = a[j1];
                xi = a[j1 + 1];
                yr = a[k1];
                yi = a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                j1 += m;
                k1 -= m;
                xr = a[j1];
                xi = a[j1 + 1];
                yr = a[k1];
                yi = a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                j1 += m;
                k1 += 2 * m;
                xr = a[j1];
                xi = a[j1 + 1];
                yr = a[k1];
                yi = a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                let mut i = n >> 1;
                while i > {
                    k ^= i;
                    k
                } {
                    i >>= 1;
                }
            }
            j1 = j0 + k0 + m;
            k1 = j1 + m;
            xr = a[j1];
            xi = a[j1 + 1];
            yr = a[k1];
            yi = a[k1 + 1];
            a[j1] = yr;
            a[j1 + 1] = yi;
            a[k1] = xr;
            a[k1 + 1] = xi;
            let mut i = n >> 1;
            while i > {
                j0 ^= i;
                j0
            } {
                i >>= 1;
            }
        }
    } else {
        let mut j0 = 0;
        for k0 in (2..m).step_by(2) {
            let mut i = n >> 1;
            while i > {
                j0 ^= i;
                j0
            } {
                i >>= 1;
            }
            let mut k = k0;
            for j in (j0..(j0 + k0)).step_by(2) {
                xr = a[j];
                xi = a[j + 1];
                yr = a[k];
                yi = a[k + 1];
                a[j] = yr;
                a[j + 1] = yi;
                a[k] = xr;
                a[k + 1] = xi;
                j1 = j + m;
                k1 = k + m;
                xr = a[j1];
                xi = a[j1 + 1];
                yr = a[k1];
                yi = a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                let mut i = n >> 1;
                while i > {
                    k ^= i;
                    k
                } {
                    i >>= 1;
                }
            }
        }
    }
}

fn bitrv2conf(n: usize, a: &mut [f64]) {
    let mut l = n >> 2;
    let mut m = 2;
    while m < l {
        l >>= 1;
        m <<= 1;
    }
    if m == l {
        let mut j0: usize = 0;
        for k0 in (0..m).step_by(2) {
            let mut k = k0;
            for j in (j0..(j0 + k0)).step_by(2) {
                let mut xr = a[j];
                let mut xi = -a[j + 1];
                let mut yr = a[k];
                let mut yi = -a[k + 1];
                a[j] = yr;
                a[j + 1] = yi;
                a[k] = xr;
                a[k + 1] = xi;
                let mut j1 = j + m;
                let mut k1 = k + 2 * m;
                xr = a[j1];
                xi = -a[j1 + 1];
                yr = a[k1];
                yi = -a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                j1 += m;
                k1 -= m;
                xr = a[j1];
                xi = -a[j1 + 1];
                yr = a[k1];
                yi = -a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                j1 += m;
                k1 += 2 * m;
                xr = a[j1];
                xi = -a[j1 + 1];
                yr = a[k1];
                yi = -a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                let mut i = n >> 1;
                while i > {
                    k ^= i;
                    k
                } {
                    i >>= 1
                }
            }
            let mut k1 = j0 + k0;
            a[k1 + 1] = -a[k1 + 1];
            let j1 = k1 + m;
            k1 = j1 + m;
            let xr = a[j1];
            let xi = -a[j1 + 1];
            let yr = a[k1];
            let yi = -a[k1 + 1];
            a[j1] = yr;
            a[j1 + 1] = yi;
            a[k1] = xr;
            a[k1 + 1] = xi;
            k1 += m;
            a[k1 + 1] = -a[k1 + 1];
            let mut i = n >> 1;
            while i > {
                j0 ^= i;
                j0
            } {
                i >>= 1;
            }
        }
    } else {
        a[1] = -a[1];
        a[m + 1] = -a[m + 1];
        let mut j0 = 0;
        for k0 in (2..m).step_by(2) {
            let mut i = n >> 1;
            while i > {
                j0 ^= i;
                j0
            } {
                i >>= 1;
            }
            let mut k = k0;
            for j in (j0..(j0 + k0)).step_by(2) {
                let mut xr = a[j];
                let mut xi = -a[j + 1];
                let mut yr = a[k];
                let mut yi = -a[k + 1];
                a[j] = yr;
                a[j + 1] = yi;
                a[k] = xr;
                a[k + 1] = xi;
                let j1 = j + m;
                let k1 = k + m;
                xr = a[j1];
                xi = -a[j1 + 1];
                yr = a[k1];
                yi = -a[k1 + 1];
                a[j1] = yr;
                a[j1 + 1] = yi;
                a[k1] = xr;
                a[k1 + 1] = xi;
                let mut i = n >> 1;
                while i > {
                    k ^= i;
                    k
                } {
                    i >>= 1;
                }
            }
            let k1 = j0 + k0;
            a[k1 + 1] = -a[k1 + 1];
            a[k1 + m + 1] = -a[k1 + m + 1];
        }
    }
}

fn bitrv216(a: &mut [f64]) {
    let x1r = a[2];
    let x1i = a[3];
    let x2r = a[4];
    let x2i = a[5];
    let x3r = a[6];
    let x3i = a[7];
    let x4r = a[8];
    let x4i = a[9];
    let x5r = a[10];
    let x5i = a[11];
    let x7r = a[14];
    let x7i = a[15];
    let x8r = a[16];
    let x8i = a[17];
    let x10r = a[20];
    let x10i = a[21];
    let x11r = a[22];
    let x11i = a[23];
    let x12r = a[24];
    let x12i = a[25];
    let x13r = a[26];
    let x13i = a[27];
    let x14r = a[28];
    let x14i = a[29];
    a[2] = x8r;
    a[3] = x8i;
    a[4] = x4r;
    a[5] = x4i;
    a[6] = x12r;
    a[7] = x12i;
    a[8] = x2r;
    a[9] = x2i;
    a[10] = x10r;
    a[11] = x10i;
    a[14] = x14r;
    a[15] = x14i;
    a[16] = x1r;
    a[17] = x1i;
    a[20] = x5r;
    a[21] = x5i;
    a[22] = x13r;
    a[23] = x13i;
    a[24] = x3r;
    a[25] = x3i;
    a[26] = x11r;
    a[27] = x11i;
    a[28] = x7r;
    a[29] = x7i;
}

fn bitrv216neg(a: &mut [f64]) {
    let x1r = a[2];
    let x1i = a[3];
    let x2r = a[4];
    let x2i = a[5];
    let x3r = a[6];
    let x3i = a[7];
    let x4r = a[8];
    let x4i = a[9];
    let x5r = a[10];
    let x5i = a[11];
    let x6r = a[12];
    let x6i = a[13];
    let x7r = a[14];
    let x7i = a[15];
    let x8r = a[16];
    let x8i = a[17];
    let x9r = a[18];
    let x9i = a[19];
    let x10r = a[20];
    let x10i = a[21];
    let x11r = a[22];
    let x11i = a[23];
    let x12r = a[24];
    let x12i = a[25];
    let x13r = a[26];
    let x13i = a[27];
    let x14r = a[28];
    let x14i = a[29];
    let x15r = a[30];
    let x15i = a[31];
    a[2] = x15r;
    a[3] = x15i;
    a[4] = x7r;
    a[5] = x7i;
    a[6] = x11r;
    a[7] = x11i;
    a[8] = x3r;
    a[9] = x3i;
    a[10] = x13r;
    a[11] = x13i;
    a[12] = x5r;
    a[13] = x5i;
    a[14] = x9r;
    a[15] = x9i;
    a[16] = x1r;
    a[17] = x1i;
    a[18] = x14r;
    a[19] = x14i;
    a[20] = x6r;
    a[21] = x6i;
    a[22] = x10r;
    a[23] = x10i;
    a[24] = x2r;
    a[25] = x2i;
    a[26] = x12r;
    a[27] = x12i;
    a[28] = x4r;
    a[29] = x4i;
    a[30] = x8r;
    a[31] = x8i;
}

fn bitrv208(a: &mut [f64]) {
    let x1r = a[2];
    let x1i = a[3];
    let x3r = a[6];
    let x3i = a[7];
    let x4r = a[8];
    let x4i = a[9];
    let x6r = a[12];
    let x6i = a[13];
    a[2] = x4r;
    a[3] = x4i;
    a[6] = x6r;
    a[7] = x6i;
    a[8] = x1r;
    a[9] = x1i;
    a[12] = x3r;
    a[13] = x3i;
}

fn bitrv208neg(a: &mut [f64]) {
    let x1r = a[2];
    let x1i = a[3];
    let x2r = a[4];
    let x2i = a[5];
    let x3r = a[6];
    let x3i = a[7];
    let x4r = a[8];
    let x4i = a[9];
    let x5r = a[10];
    let x5i = a[11];
    let x6r = a[12];
    let x6i = a[13];
    let x7r = a[14];
    let x7i = a[15];
    a[2] = x7r;
    a[3] = x7i;
    a[4] = x3r;
    a[5] = x3i;
    a[6] = x5r;
    a[7] = x5i;
    a[8] = x1r;
    a[9] = x1i;
    a[10] = x6r;
    a[11] = x6i;
    a[12] = x2r;
    a[13] = x2i;
    a[14] = x4r;
    a[15] = x4i;
}

fn bitrv1(n: usize, a: &mut [f64]) {
    let mut l = n >> 2;
    let mut m = 1;

    while m < l {
        l >>= 1;
        m <<= 1;
    }
    if m == l {
        let mut j0 = 0;
        for k0 in 0..m {
            let mut k = k0;
            for j in j0..(j0 + k0) {
                let mut x = a[j];
                a[j] = a[k];
                a[k] = x;
                let mut j1 = j + m;
                let mut k1 = k + 2 * m;
                x = a[j1];
                a[j1] = a[k1];
                a[k1] = x;
                j1 += m;
                k1 -= m;
                x = a[j1];
                a[j1] = a[k1];
                a[k1] = x;
                j1 += m;
                k1 += 2 * m;
                x = a[j1];
                a[j1] = a[k1];
                a[k1] = x;
                let mut i = n >> 1;
                while i > {
                    k ^= l;
                    k
                } {
                    i >>= 1
                }
            }
            let j1 = j0 + k0 + m;
            let k1 = j1 + m;
            let x = a[j1];
            a[j1] = a[k1];
            a[k1] = x;
            let mut i = n >> 1;
            while i > {
                j0 ^= i;
                j0
            } {
                i >>= 1;
            }
        }
    } else {
        let mut j0 = 0;
        for k0 in 1..m {
            let mut i = n >> 1;
            while i > {
                j0 ^= i;
                j0
            } {
                i >>= 1;
            }
            let mut k = k0;
            for j in j0..(j0 + k0) {
                let mut x = a[j];
                a[j] = a[k];
                a[k] = x;
                let j1 = j + m;
                let k1 = k + m;
                x = a[j1];
                a[j1] = a[k1];
                a[k1] = x;
                i = n >> 1;
                while i > {
                    k ^= i;
                    k
                } {
                    i >>= 1;
                }
            }
        }
    }
}

fn cftb1st(n: usize, a: &mut [f64]) {
    let mh = n >> 3;
    let m = 2 * mh;
    let j1 = m;
    let j2 = j1 + m;
    let j3 = j2 + m;
    let mut x0r = a[0] + a[j2];
    let mut x0i = -a[1] - a[j2 + 1];
    let mut x1r = a[0] - a[j2];
    let mut x1i = -a[1] + a[j2 + 1];
    let mut x2r = a[j1] + a[j3];
    let mut x2i = a[j1 + 1] + a[j3 + 1];
    let mut x3r = a[j1] - a[j3];
    let mut x3i = a[j1 + 1] - a[j3 + 1];
    a[0] = x0r + x2r;
    a[1] = x0i - x2i;
    a[j1] = x0r - x2r;
    a[j1 + 1] = x0i + x2i;
    a[j2] = x1r + x3i;
    a[j2 + 1] = x1i + x3r;
    a[j3] = x1r - x3i;
    a[j3 + 1] = x1i - x3r;
    let mut wd1r = 1f64;
    let mut wd1i = 0f64;
    let mut wd3r = 1f64;
    let mut wd3i = 0f64;
    let ew = FRAC_PI_2 / (m as f64);
    let w1r = (2. * ew).cos();
    let w1i = (2. * ew).sin();
    let mut wk1r = w1r;
    let mut wk1i = w1i;
    let ss1 = 2. * w1i;
    let mut wk3i = 2. * ss1 * wk1r;
    let mut wk3r = wk1r - wk3i * wk1i;
    wk3i = wk1i - wk3i * wk1r;
    let ss3 = 2. * wk3i;
    let mut i = 0;
    loop {
        let mut i0 = i + 4 * CDFT_LOOP_DIV;
        if i0 > mh - 4 {
            i0 = mh - 4;
        }
        for j in ((i + 2)..i0).step_by(4) {
            wd1r -= ss1 * wk1i;
            wd1i += ss1 * wk1r;
            wd3r -= ss3 * wk3i;
            wd3i += ss3 * wk3r;
            let mut j1 = j + m;
            let mut j2 = j1 + m;
            let mut j3 = j2 + m;
            x0r = a[j] + a[j2];
            x0i = -a[j + 1] - a[j2 + 1];
            x1r = a[j] - a[j2];
            x1i = -a[j + 1] + a[j2 + 1];
            x2r = a[j1] + a[j3];
            x2i = a[j1 + 1] + a[j3 + 1];
            x3r = a[j1] - a[j3];
            x3i = a[j1 + 1] - a[j3 + 1];
            a[j] = x0r + x2r;
            a[j + 1] = x0i - x2i;
            a[j1] = x0r - x2r;
            a[j1 + 1] = x0i + x2i;
            x0r = x1r + x3i;
            x0i = x1i + x3r;
            a[j2] = wk1r * x0r - wk1i * x0i;
            a[j2 + 1] = wk1r * x0i + wk1i * x0r;
            x0r = x1r - x3i;
            x0i = x1i - x3r;
            a[j3] = wk3r * x0r + wk3i * x0i;
            a[j3 + 1] = wk3r * x0i - wk3i * x0r;
            x0r = a[j + 2] + a[j2 + 2];
            x0i = -a[j + 3] - a[j2 + 3];
            x1r = a[j + 2] - a[j2 + 2];
            x1i = -a[j + 3] + a[j2 + 3];
            x2r = a[j1 + 2] + a[j3 + 2];
            x2i = a[j1 + 3] + a[j3 + 3];
            x3r = a[j1 + 2] - a[j3 + 2];
            x3i = a[j1 + 3] - a[j3 + 3];
            a[j + 2] = x0r + x2r;
            a[j + 3] = x0i - x2i;
            a[j1 + 2] = x0r - x2r;
            a[j1 + 3] = x0i + x2i;
            x0r = x1r + x3i;
            x0i = x1i + x3r;
            a[j2 + 2] = wd1r * x0r - wd1i * x0i;
            a[j2 + 3] = wd1r * x0i + wd1i * x0r;
            x0r = x1r - x3i;
            x0i = x1i - x3r;
            a[j3 + 2] = wd3r * x0r + wd3i * x0i;
            a[j3 + 3] = wd3r * x0i - wd3i * x0r;
            let j0 = m - j;
            j1 = j0 + m;
            j2 = j1 + m;
            j3 = j2 + m;
            x0r = a[j0] + a[j2];
            x0i = -a[j0 + 1] - a[j2 + 1];
            x1r = a[j0] - a[j2];
            x1i = -a[j0 + 1] + a[j2 + 1];
            x2r = a[j1] + a[j3];
            x2i = a[j1 + 1] + a[j3 + 1];
            x3r = a[j1] - a[j3];
            x3i = a[j1 + 1] - a[j3 + 1];
            a[j0] = x0r + x2r;
            a[j0 + 1] = x0i - x2i;
            a[j1] = x0r - x2r;
            a[j1 + 1] = x0i + x2i;
            x0r = x1r + x3i;
            x0i = x1i + x3r;
            a[j2] = wk1i * x0r - wk1r * x0i;
            a[j2 + 1] = wk1i * x0i + wk1r * x0r;
            x0r = x1r - x3i;
            x0i = x1i - x3r;
            a[j3] = wk3i * x0r + wk3r * x0i;
            a[j3 + 1] = wk3i * x0i - wk3r * x0r;
            x0r = a[j0 - 2] + a[j2 - 2];
            x0i = -a[j0 - 1] - a[j2 - 1];
            x1r = a[j0 - 2] - a[j2 - 2];
            x1i = -a[j0 - 1] + a[j2 - 1];
            x2r = a[j1 - 2] + a[j3 - 2];
            x2i = a[j1 - 1] + a[j3 - 1];
            x3r = a[j1 - 2] - a[j3 - 2];
            x3i = a[j1 - 1] - a[j3 - 1];
            a[j0 - 2] = x0r + x2r;
            a[j0 - 1] = x0i - x2i;
            a[j1 - 2] = x0r - x2r;
            a[j1 - 1] = x0i + x2i;
            x0r = x1r + x3i;
            x0i = x1i + x3r;
            a[j2 - 2] = wd1i * x0r - wd1r * x0i;
            a[j2 - 1] = wd1i * x0i + wd1r * x0r;
            x0r = x1r - x3i;
            x0i = x1i - x3r;
            a[j3 - 2] = wd3i * x0r + wd3r * x0i;
            a[j3 - 1] = wd3i * x0i - wd3r * x0r;
            wk1r -= ss1 * wd1i;
            wk1i += ss1 * wd1r;
            wk3r -= ss3 * wd3i;
            wk3i += ss3 * wd3r;
        }
        if i0 == mh - 4 {
            break;
        }
        wd1r = (ew * i0 as f64).cos();
        wd1i = (ew * i0 as f64).sin();
        wd3i = 4. * wd1i * wd1r;
        wd3r = wd1r - wd3i * wd1i;
        wd3i = wd1i - wd3i * wd1r;
        wk1r = w1r * wd1r - w1i * wd1i;
        wk1i = w1r * wd1i + w1i * wd1r;
        wk3i = 4. * wk1i * wk1r;
        wk3r = wk1r - wk3i * wk1i;
        wk3i = wk1i - wk3i * wk1r;
        i = i0;
    }
    wd1r -= ss1 * wk1i;
    let j0 = mh;
    let j1 = j0 + m;
    let j2 = j1 + m;
    let j3 = j2 + m;
    x0r = a[j0 - 2] + a[j2 - 2];
    x0i = -a[j0 - 1] - a[j2 - 1];
    x1r = a[j0 - 2] - a[j2 - 2];
    x1i = -a[j0 - 1] + a[j2 - 1];
    x2r = a[j1 - 2] + a[j3 - 2];
    x2i = a[j1 - 1] + a[j3 - 1];
    x3r = a[j1 - 2] - a[j3 - 2];
    x3i = a[j1 - 1] - a[j3 - 1];
    a[j0 - 2] = x0r + x2r;
    a[j0 - 1] = x0i - x2i;
    a[j1 - 2] = x0r - x2r;
    a[j1 - 1] = x0i + x2i;
    x0r = x1r + x3i;
    x0i = x1i + x3r;
    a[j2 - 2] = wk1r * x0r - wk1i * x0i;
    a[j2 - 1] = wk1r * x0i + wk1i * x0r;
    x0r = x1r - x3i;
    x0i = x1i - x3r;
    a[j3 - 2] = wk3r * x0r + wk3i * x0i;
    a[j3 - 1] = wk3r * x0i - wk3i * x0r;
    x0r = a[j0] + a[j2];
    x0i = -a[j0 + 1] - a[j2 + 1];
    x1r = a[j0] - a[j2];
    x1i = -a[j0 + 1] + a[j2 + 1];
    x2r = a[j1] + a[j3];
    x2i = a[j1 + 1] + a[j3 + 1];
    x3r = a[j1] - a[j3];
    x3i = a[j1 + 1] - a[j3 + 1];
    a[j0] = x0r + x2r;
    a[j0 + 1] = x0i - x2i;
    a[j1] = x0r - x2r;
    a[j1 + 1] = x0i + x2i;
    x0r = x1r + x3i;
    x0i = x1i + x3r;
    a[j2] = wd1r * (x0r - x0i);
    a[j2 + 1] = wd1r * (x0i + x0r);
    x0r = x1r - x3i;
    x0i = x1i - x3r;
    a[j3] = -wd1r * (x0r + x0i);
    a[j3 + 1] = -wd1r * (x0i - x0r);
    x0r = a[j0 + 2] + a[j2 + 2];
    x0i = -a[j0 + 3] - a[j2 + 3];
    x1r = a[j0 + 2] - a[j2 + 2];
    x1i = -a[j0 + 3] + a[j2 + 3];
    x2r = a[j1 + 2] + a[j3 + 2];
    x2i = a[j1 + 3] + a[j3 + 3];
    x3r = a[j1 + 2] - a[j3 + 2];
    x3i = a[j1 + 3] - a[j3 + 3];
    a[j0 + 2] = x0r + x2r;
    a[j0 + 3] = x0i - x2i;
    a[j1 + 2] = x0r - x2r;
    a[j1 + 3] = x0i + x2i;
    x0r = x1r + x3i;
    x0i = x1i + x3r;
    a[j2 + 2] = wk1i * x0r - wk1r * x0i;
    a[j2 + 3] = wk1i * x0i + wk1r * x0r;
    x0r = x1r - x3i;
    x0i = x1i - x3r;
    a[j3 + 2] = wk3i * x0r + wk3r * x0i;
    a[j3 + 3] = wk3i * x0i - wk3r * x0r;
}

fn cftrec1(n: usize, a: &mut [f64]) {
    let m = n >> 2;
    cftmdl1(n, a);
    if n > CDFT_RECURSIVE_N {
        cftrec1(m, &mut a[..m]);
        cftrec2(m, &mut a[m..2 * m]);
        cftrec1(m, &mut a[2 * m..3 * m]);
        cftrec1(m, &mut a[3 * m..n]);
    } else {
        cftexp1(n, a);
    }
}

fn cftrec2(n: usize, a: &mut [f64]) {
    let m = n >> 2;
    cftmdl2(n, a);
    if n > CDFT_RECURSIVE_N {
        cftrec1(m, &mut a[..m]);
        cftrec2(m, &mut a[m..2 * m]);
        cftrec1(m, &mut a[2 * m..3 * m]);
        cftrec2(m, &mut a[3 * m..n]);
    } else {
        cftexp2(n, a);
    }
}

fn cftexp1(n: usize, a: &mut [f64]) {
    let mut l = n >> 2;
    while l > 128 {
        for k in successors(Some(l), |&k| k.checked_shl(2)).take_while(|&k| k < n) {
            for j in ((k - l)..n).step_by(4 * k) {
                cftmdl1(l, &mut a[j..j + l]);
                cftmdl2(l, &mut a[k + j..k + j + l]);
                cftmdl1(l, &mut a[2 * k + j..2 * k + j + l]);
            }
        }
        cftmdl1(l, &mut a[n - l..n]);
        l >>= 2;
    }

    for k in successors(Some(l), |&k| k.checked_shl(2)).take_while(|&k| k < n) {
        for j in ((k - l)..n).step_by(4 * k) {
            cftmdl1(l, &mut a[j..j + l]);
            cftfx41(l, &mut a[j..j + l]);
            cftmdl2(l, &mut a[k + j..k + j + l]);
            cftfx42(l, &mut a[k + j..k + j + l]);
            cftmdl1(l, &mut a[2 * k + j..2 * k + j + l]);
            cftfx41(l, &mut a[2 * k + j..2 * k + j + l]);
        }
    }
    cftmdl1(l, &mut a[n - l..n]);
    cftfx41(l, &mut a[n - l..n]);
}

fn cftexp2(n: usize, a: &mut [f64]) {
    let m = n >> 1;

    let mut l = n >> 2;
    while l > 128 {
        for k in successors(Some(l), |&k| k.checked_shl(2)).take_while(|&k| k < m) {
            for j in ((k - l)..m).step_by(2 * k) {
                cftmdl1(l, &mut a[j..j + l]);
                cftmdl1(l, &mut a[m + j..m + j + l]);
            }
            for j in ((2 * k - l)..m).step_by(4 * k) {
                cftmdl2(l, &mut a[j..j + l]);
                cftmdl2(l, &mut a[m + j..m + j + l]);
            }
        }
        l >>= 2;
    }
    for k in successors(Some(l), |&k| k.checked_shl(2)).take_while(|&k| k < m) {
        for j in (k - l..m).step_by(2 * k) {
            cftmdl1(l, &mut a[j..j + l]);
            cftfx41(l, &mut a[j..j + l]);
            cftmdl1(l, &mut a[m + j..m + j + l]);
            cftfx41(l, &mut a[m + j..m + j + l]);
        }
        for j in (2 * k - l..m).step_by(4 * k) {
            cftmdl2(l, &mut a[j..j + l]);
            cftfx42(l, &mut a[j..j + l]);
            cftmdl2(l, &mut a[m + j..m + j + l]);
            cftfx42(l, &mut a[m + j..m + j + l]);
        }
    }
}

fn cftmdl1(n: usize, a: &mut [f64]) {
    let mh = n >> 3;
    let m = 2 * mh;
    let mut j1 = m;
    let mut j2 = j1 + m;
    let mut j3 = j2 + m;
    let mut x0r = a[0] + a[j2];
    let mut x0i = a[1] + a[j2 + 1];
    let mut x1r = a[0] - a[j2];
    let mut x1i = a[1] - a[j2 + 1];
    let mut x2r = a[j1] + a[j3];
    let mut x2i = a[j1 + 1] + a[j3 + 1];
    let mut x3r = a[j1] - a[j3];
    let mut x3i = a[j1 + 1] - a[j3 + 1];
    a[0] = x0r + x2r;
    a[1] = x0i + x2i;
    a[j1] = x0r - x2r;
    a[j1 + 1] = x0i - x2i;
    a[j2] = x1r - x3i;
    a[j2 + 1] = x1i + x3r;
    a[j3] = x1r + x3i;
    a[j3 + 1] = x1i - x3r;
    let mut wd1r = 1f64;
    let mut wd1i = 0f64;
    let mut wd3r = 1f64;
    let mut wd3i = 0f64;
    let ew = FRAC_PI_2 / (m as f64);
    let w1r = (2. * ew).cos();
    let w1i = (2. * ew).sin();
    let mut wk1r = w1r;
    let mut wk1i = w1i;
    let ss1 = 2. * w1i;
    let mut wk3i = 2. * ss1 * wk1r;
    let mut wk3r = wk1r - wk3i * wk1i;
    wk3i = wk1i - wk3i * wk1r;
    let ss3 = 2. * wk3i;
    let mut i = 0;
    let mut j0;
    loop {
        let mut i0 = i + 4 * CDFT_LOOP_DIV;
        if i0 > mh - 4 {
            i0 = mh - 4;
        }
        for j in ((i + 2)..i0).step_by(4) {
            wd1r -= ss1 * wk1i;
            wd1i += ss1 * wk1r;
            wd3r -= ss3 * wk3i;
            wd3i += ss3 * wk3r;
            j1 = j + m;
            j2 = j1 + m;
            j3 = j2 + m;
            x0r = a[j] + a[j2];
            x0i = a[j + 1] + a[j2 + 1];
            x1r = a[j] - a[j2];
            x1i = a[j + 1] - a[j2 + 1];
            x2r = a[j1] + a[j3];
            x2i = a[j1 + 1] + a[j3 + 1];
            x3r = a[j1] - a[j3];
            x3i = a[j1 + 1] - a[j3 + 1];
            a[j] = x0r + x2r;
            a[j + 1] = x0i + x2i;
            a[j1] = x0r - x2r;
            a[j1 + 1] = x0i - x2i;
            x0r = x1r - x3i;
            x0i = x1i + x3r;
            a[j2] = wk1r * x0r - wk1i * x0i;
            a[j2 + 1] = wk1r * x0i + wk1i * x0r;
            x0r = x1r + x3i;
            x0i = x1i - x3r;
            a[j3] = wk3r * x0r + wk3i * x0i;
            a[j3 + 1] = wk3r * x0i - wk3i * x0r;
            x0r = a[j + 2] + a[j2 + 2];
            x0i = a[j + 3] + a[j2 + 3];
            x1r = a[j + 2] - a[j2 + 2];
            x1i = a[j + 3] - a[j2 + 3];
            x2r = a[j1 + 2] + a[j3 + 2];
            x2i = a[j1 + 3] + a[j3 + 3];
            x3r = a[j1 + 2] - a[j3 + 2];
            x3i = a[j1 + 3] - a[j3 + 3];
            a[j + 2] = x0r + x2r;
            a[j + 3] = x0i + x2i;
            a[j1 + 2] = x0r - x2r;
            a[j1 + 3] = x0i - x2i;
            x0r = x1r - x3i;
            x0i = x1i + x3r;
            a[j2 + 2] = wd1r * x0r - wd1i * x0i;
            a[j2 + 3] = wd1r * x0i + wd1i * x0r;
            x0r = x1r + x3i;
            x0i = x1i - x3r;
            a[j3 + 2] = wd3r * x0r + wd3i * x0i;
            a[j3 + 3] = wd3r * x0i - wd3i * x0r;
            j0 = m - j;
            j1 = j0 + m;
            j2 = j1 + m;
            j3 = j2 + m;
            x0r = a[j0] + a[j2];
            x0i = a[j0 + 1] + a[j2 + 1];
            x1r = a[j0] - a[j2];
            x1i = a[j0 + 1] - a[j2 + 1];
            x2r = a[j1] + a[j3];
            x2i = a[j1 + 1] + a[j3 + 1];
            x3r = a[j1] - a[j3];
            x3i = a[j1 + 1] - a[j3 + 1];
            a[j0] = x0r + x2r;
            a[j0 + 1] = x0i + x2i;
            a[j1] = x0r - x2r;
            a[j1 + 1] = x0i - x2i;
            x0r = x1r - x3i;
            x0i = x1i + x3r;
            a[j2] = wk1i * x0r - wk1r * x0i;
            a[j2 + 1] = wk1i * x0i + wk1r * x0r;
            x0r = x1r + x3i;
            x0i = x1i - x3r;
            a[j3] = wk3i * x0r + wk3r * x0i;
            a[j3 + 1] = wk3i * x0i - wk3r * x0r;
            x0r = a[j0 - 2] + a[j2 - 2];
            x0i = a[j0 - 1] + a[j2 - 1];
            x1r = a[j0 - 2] - a[j2 - 2];
            x1i = a[j0 - 1] - a[j2 - 1];
            x2r = a[j1 - 2] + a[j3 - 2];
            x2i = a[j1 - 1] + a[j3 - 1];
            x3r = a[j1 - 2] - a[j3 - 2];
            x3i = a[j1 - 1] - a[j3 - 1];
            a[j0 - 2] = x0r + x2r;
            a[j0 - 1] = x0i + x2i;
            a[j1 - 2] = x0r - x2r;
            a[j1 - 1] = x0i - x2i;
            x0r = x1r - x3i;
            x0i = x1i + x3r;
            a[j2 - 2] = wd1i * x0r - wd1r * x0i;
            a[j2 - 1] = wd1i * x0i + wd1r * x0r;
            x0r = x1r + x3i;
            x0i = x1i - x3r;
            a[j3 - 2] = wd3i * x0r + wd3r * x0i;
            a[j3 - 1] = wd3i * x0i - wd3r * x0r;
            wk1r -= ss1 * wd1i;
            wk1i += ss1 * wd1r;
            wk3r -= ss3 * wd3i;
            wk3i += ss3 * wd3r;
        }
        if i0 == mh - 4 {
            break;
        }
        wd1r = (ew * i0 as f64).cos();
        wd1i = (ew * i0 as f64).sin();
        wd3i = 4. * wd1i * wd1r;
        wd3r = wd1r - wd3i * wd1i;
        wd3i = wd1i - wd3i * wd1r;
        wk1r = w1r * wd1r - w1i * wd1i;
        wk1i = w1r * wd1i + w1i * wd1r;
        wk3i = 4. * wk1i * wk1r;
        wk3r = wk1r - wk3i * wk1i;
        wk3i = wk1i - wk3i * wk1r;
        i = i0;
    }
    wd1r -= ss1 * wk1i;
    j0 = mh;
    j1 = j0 + m;
    j2 = j1 + m;
    j3 = j2 + m;
    x0r = a[j0 - 2] + a[j2 - 2];
    x0i = a[j0 - 1] + a[j2 - 1];
    x1r = a[j0 - 2] - a[j2 - 2];
    x1i = a[j0 - 1] - a[j2 - 1];
    x2r = a[j1 - 2] + a[j3 - 2];
    x2i = a[j1 - 1] + a[j3 - 1];
    x3r = a[j1 - 2] - a[j3 - 2];
    x3i = a[j1 - 1] - a[j3 - 1];
    a[j0 - 2] = x0r + x2r;
    a[j0 - 1] = x0i + x2i;
    a[j1 - 2] = x0r - x2r;
    a[j1 - 1] = x0i - x2i;
    x0r = x1r - x3i;
    x0i = x1i + x3r;
    a[j2 - 2] = wk1r * x0r - wk1i * x0i;
    a[j2 - 1] = wk1r * x0i + wk1i * x0r;
    x0r = x1r + x3i;
    x0i = x1i - x3r;
    a[j3 - 2] = wk3r * x0r + wk3i * x0i;
    a[j3 - 1] = wk3r * x0i - wk3i * x0r;
    x0r = a[j0] + a[j2];
    x0i = a[j0 + 1] + a[j2 + 1];
    x1r = a[j0] - a[j2];
    x1i = a[j0 + 1] - a[j2 + 1];
    x2r = a[j1] + a[j3];
    x2i = a[j1 + 1] + a[j3 + 1];
    x3r = a[j1] - a[j3];
    x3i = a[j1 + 1] - a[j3 + 1];
    a[j0] = x0r + x2r;
    a[j0 + 1] = x0i + x2i;
    a[j1] = x0r - x2r;
    a[j1 + 1] = x0i - x2i;
    x0r = x1r - x3i;
    x0i = x1i + x3r;
    a[j2] = wd1r * (x0r - x0i);
    a[j2 + 1] = wd1r * (x0i + x0r);
    x0r = x1r + x3i;
    x0i = x1i - x3r;
    a[j3] = -wd1r * (x0r + x0i);
    a[j3 + 1] = -wd1r * (x0i - x0r);
    x0r = a[j0 + 2] + a[j2 + 2];
    x0i = a[j0 + 3] + a[j2 + 3];
    x1r = a[j0 + 2] - a[j2 + 2];
    x1i = a[j0 + 3] - a[j2 + 3];
    x2r = a[j1 + 2] + a[j3 + 2];
    x2i = a[j1 + 3] + a[j3 + 3];
    x3r = a[j1 + 2] - a[j3 + 2];
    x3i = a[j1 + 3] - a[j3 + 3];
    a[j0 + 2] = x0r + x2r;
    a[j0 + 3] = x0i + x2i;
    a[j1 + 2] = x0r - x2r;
    a[j1 + 3] = x0i - x2i;
    x0r = x1r - x3i;
    x0i = x1i + x3r;
    a[j2 + 2] = wk1i * x0r - wk1r * x0i;
    a[j2 + 3] = wk1i * x0i + wk1r * x0r;
    x0r = x1r + x3i;
    x0i = x1i - x3r;
    a[j3 + 2] = wk3i * x0r + wk3r * x0i;
    a[j3 + 3] = wk3i * x0i - wk3r * x0r;
}

fn cftmdl2(n: usize, a: &mut [f64]) {
    let mh = n >> 3;
    let m = 2 * mh;
    let wn4r = WR5000;
    let mut j1 = m;
    let mut j2 = j1 + m;
    let mut j3 = j2 + m;
    let mut x0r = a[0] - a[j2 + 1];
    let mut x0i = a[1] + a[j2];
    let mut x1r = a[0] + a[j2 + 1];
    let mut x1i = a[1] - a[j2];
    let mut x2r: f64 = a[j1] - a[j3 + 1];
    let mut x2i: f64 = a[j1 + 1] + a[j3];
    let mut x3r: f64 = a[j1] + a[j3 + 1];
    let mut x3i: f64 = a[j1 + 1] - a[j3];
    let mut y0r = wn4r * (x2r - x2i);
    let mut y0i = wn4r * (x2i + x2r);
    let mut y2r;
    let mut y2i;
    a[0] = x0r + y0r;
    a[1] = x0i + y0i;
    a[j1] = x0r - y0r;
    a[j1 + 1] = x0i - y0i;
    y0r = wn4r * (x3r - x3i);
    y0i = wn4r * (x3i + x3r);
    a[j2] = x1r - y0i;
    a[j2 + 1] = x1i + y0r;
    a[j3] = x1r + y0i;
    a[j3 + 1] = x1i - y0r;
    let mut wl1r = 1f64;
    let mut wl1i = 0f64;
    let mut wl3r = 1f64;
    let mut wl3i = 0f64;
    let mut we1r = wn4r;
    let mut we1i = wn4r;
    let mut we3r = -wn4r;
    let mut we3i = -wn4r;
    let ew = FRAC_PI_2 / (2. * m as f64);
    let w1r = (2. * ew).cos();
    let w1i = (2. * ew).sin();
    let mut wk1r = w1r;
    let mut wk1i = w1i;
    let mut wd1r = wn4r * (w1r - w1i);
    let mut wd1i = wn4r * (w1i + w1r);
    let ss1 = 2. * w1i;
    let mut wk3i = 2. * ss1 * wk1r;
    let mut wk3r = wk1r - wk3i * wk1i;
    wk3i = wk1i - wk3i * wk1r;
    let ss3 = 2. * wk3i;
    let mut wd3r = -wn4r * (wk3r - wk3i);
    let mut wd3i = -wn4r * (wk3i + wk3r);
    let mut i = 0;
    let mut j0;
    loop {
        let mut i0 = i + 4 * CDFT_LOOP_DIV;
        if i0 > mh - 4 {
            i0 = mh - 4;
        }
        for j in ((i + 2)..i0).step_by(4) {
            wl1r -= ss1 * wk1i;
            wl1i += ss1 * wk1r;
            wl3r -= ss3 * wk3i;
            wl3i += ss3 * wk3r;
            we1r -= ss1 * wd1i;
            we1i += ss1 * wd1r;
            we3r -= ss3 * wd3i;
            we3i += ss3 * wd3r;
            j1 = j + m;
            j2 = j1 + m;
            j3 = j2 + m;
            x0r = a[j] - a[j2 + 1];
            x0i = a[j + 1] + a[j2];
            x1r = a[j] + a[j2 + 1];
            x1i = a[j + 1] - a[j2];
            x2r = a[j1] - a[j3 + 1];
            x2i = a[j1 + 1] + a[j3];
            x3r = a[j1] + a[j3 + 1];
            x3i = a[j1 + 1] - a[j3];
            y0r = wk1r * x0r - wk1i * x0i;
            y0i = wk1r * x0i + wk1i * x0r;
            y2r = wd1r * x2r - wd1i * x2i;
            y2i = wd1r * x2i + wd1i * x2r;
            a[j] = y0r + y2r;
            a[j + 1] = y0i + y2i;
            a[j1] = y0r - y2r;
            a[j1 + 1] = y0i - y2i;
            y0r = wk3r * x1r + wk3i * x1i;
            y0i = wk3r * x1i - wk3i * x1r;
            y2r = wd3r * x3r + wd3i * x3i;
            y2i = wd3r * x3i - wd3i * x3r;
            a[j2] = y0r + y2r;
            a[j2 + 1] = y0i + y2i;
            a[j3] = y0r - y2r;
            a[j3 + 1] = y0i - y2i;
            x0r = a[j + 2] - a[j2 + 3];
            x0i = a[j + 3] + a[j2 + 2];
            x1r = a[j + 2] + a[j2 + 3];
            x1i = a[j + 3] - a[j2 + 2];
            x2r = a[j1 + 2] - a[j3 + 3];
            x2i = a[j1 + 3] + a[j3 + 2];
            x3r = a[j1 + 2] + a[j3 + 3];
            x3i = a[j1 + 3] - a[j3 + 2];
            y0r = wl1r * x0r - wl1i * x0i;
            y0i = wl1r * x0i + wl1i * x0r;
            y2r = we1r * x2r - we1i * x2i;
            y2i = we1r * x2i + we1i * x2r;
            a[j + 2] = y0r + y2r;
            a[j + 3] = y0i + y2i;
            a[j1 + 2] = y0r - y2r;
            a[j1 + 3] = y0i - y2i;
            y0r = wl3r * x1r + wl3i * x1i;
            y0i = wl3r * x1i - wl3i * x1r;
            y2r = we3r * x3r + we3i * x3i;
            y2i = we3r * x3i - we3i * x3r;
            a[j2 + 2] = y0r + y2r;
            a[j2 + 3] = y0i + y2i;
            a[j3 + 2] = y0r - y2r;
            a[j3 + 3] = y0i - y2i;
            j0 = m - j;
            j1 = j0 + m;
            j2 = j1 + m;
            j3 = j2 + m;
            x0r = a[j0] - a[j2 + 1];
            x0i = a[j0 + 1] + a[j2];
            x1r = a[j0] + a[j2 + 1];
            x1i = a[j0 + 1] - a[j2];
            x2r = a[j1] - a[j3 + 1];
            x2i = a[j1 + 1] + a[j3];
            x3r = a[j1] + a[j3 + 1];
            x3i = a[j1 + 1] - a[j3];
            y0r = wd1i * x0r - wd1r * x0i;
            y0i = wd1i * x0i + wd1r * x0r;
            y2r = wk1i * x2r - wk1r * x2i;
            y2i = wk1i * x2i + wk1r * x2r;
            a[j0] = y0r + y2r;
            a[j0 + 1] = y0i + y2i;
            a[j1] = y0r - y2r;
            a[j1 + 1] = y0i - y2i;
            y0r = wd3i * x1r + wd3r * x1i;
            y0i = wd3i * x1i - wd3r * x1r;
            y2r = wk3i * x3r + wk3r * x3i;
            y2i = wk3i * x3i - wk3r * x3r;
            a[j2] = y0r + y2r;
            a[j2 + 1] = y0i + y2i;
            a[j3] = y0r - y2r;
            a[j3 + 1] = y0i - y2i;
            x0r = a[j0 - 2] - a[j2 - 1];
            x0i = a[j0 - 1] + a[j2 - 2];
            x1r = a[j0 - 2] + a[j2 - 1];
            x1i = a[j0 - 1] - a[j2 - 2];
            x2r = a[j1 - 2] - a[j3 - 1];
            x2i = a[j1 - 1] + a[j3 - 2];
            x3r = a[j1 - 2] + a[j3 - 1];
            x3i = a[j1 - 1] - a[j3 - 2];
            y0r = we1i * x0r - we1r * x0i;
            y0i = we1i * x0i + we1r * x0r;
            y2r = wl1i * x2r - wl1r * x2i;
            y2i = wl1i * x2i + wl1r * x2r;
            a[j0 - 2] = y0r + y2r;
            a[j0 - 1] = y0i + y2i;
            a[j1 - 2] = y0r - y2r;
            a[j1 - 1] = y0i - y2i;
            y0r = we3i * x1r + we3r * x1i;
            y0i = we3i * x1i - we3r * x1r;
            y2r = wl3i * x3r + wl3r * x3i;
            y2i = wl3i * x3i - wl3r * x3r;
            a[j2 - 2] = y0r + y2r;
            a[j2 - 1] = y0i + y2i;
            a[j3 - 2] = y0r - y2r;
            a[j3 - 1] = y0i - y2i;
            wk1r -= ss1 * wl1i;
            wk1i += ss1 * wl1r;
            wk3r -= ss3 * wl3i;
            wk3i += ss3 * wl3r;
            wd1r -= ss1 * we1i;
            wd1i += ss1 * we1r;
            wd3r -= ss3 * we3i;
            wd3i += ss3 * we3r;
        }
        if i0 == mh - 4 {
            break;
        }
        wl1r = (ew * i0 as f64).cos();
        wl1i = (ew * i0 as f64).sin();
        wl3i = 4. * wl1i * wl1r;
        wl3r = wl1r - wl3i * wl1i;
        wl3i = wl1i - wl3i * wl1r;
        we1r = wn4r * (wl1r - wl1i);
        we1i = wn4r * (wl1i + wl1r);
        we3r = -wn4r * (wl3r - wl3i);
        we3i = -wn4r * (wl3i + wl3r);
        wk1r = w1r * wl1r - w1i * wl1i;
        wk1i = w1r * wl1i + w1i * wl1r;
        wk3i = 4. * wk1i * wk1r;
        wk3r = wk1r - wk3i * wk1i;
        wk3i = wk1i - wk3i * wk1r;
        wd1r = wn4r * (wk1r - wk1i);
        wd1i = wn4r * (wk1i + wk1r);
        wd3r = -wn4r * (wk3r - wk3i);
        wd3i = -wn4r * (wk3i + wk3r);
        i = i0;
    }
    wl1r -= ss1 * wk1i;
    wl1i += ss1 * wk1r;
    j0 = mh;
    j1 = j0 + m;
    j2 = j1 + m;
    j3 = j2 + m;
    x0r = a[j0 - 2] - a[j2 - 1];
    x0i = a[j0 - 1] + a[j2 - 2];
    x1r = a[j0 - 2] + a[j2 - 1];
    x1i = a[j0 - 1] - a[j2 - 2];
    x2r = a[j1 - 2] - a[j3 - 1];
    x2i = a[j1 - 1] + a[j3 - 2];
    x3r = a[j1 - 2] + a[j3 - 1];
    x3i = a[j1 - 1] - a[j3 - 2];
    y0r = wk1r * x0r - wk1i * x0i;
    y0i = wk1r * x0i + wk1i * x0r;
    y2r = wd1r * x2r - wd1i * x2i;
    y2i = wd1r * x2i + wd1i * x2r;
    a[j0 - 2] = y0r + y2r;
    a[j0 - 1] = y0i + y2i;
    a[j1 - 2] = y0r - y2r;
    a[j1 - 1] = y0i - y2i;
    y0r = wk3r * x1r + wk3i * x1i;
    y0i = wk3r * x1i - wk3i * x1r;
    y2r = wd3r * x3r + wd3i * x3i;
    y2i = wd3r * x3i - wd3i * x3r;
    a[j2 - 2] = y0r + y2r;
    a[j2 - 1] = y0i + y2i;
    a[j3 - 2] = y0r - y2r;
    a[j3 - 1] = y0i - y2i;
    x0r = a[j0] - a[j2 + 1];
    x0i = a[j0 + 1] + a[j2];
    x1r = a[j0] + a[j2 + 1];
    x1i = a[j0 + 1] - a[j2];
    x2r = a[j1] - a[j3 + 1];
    x2i = a[j1 + 1] + a[j3];
    x3r = a[j1] + a[j3 + 1];
    x3i = a[j1 + 1] - a[j3];
    y0r = wl1r * x0r - wl1i * x0i;
    y0i = wl1r * x0i + wl1i * x0r;
    y2r = wl1i * x2r - wl1r * x2i;
    y2i = wl1i * x2i + wl1r * x2r;
    a[j0] = y0r + y2r;
    a[j0 + 1] = y0i + y2i;
    a[j1] = y0r - y2r;
    a[j1 + 1] = y0i - y2i;
    y0r = wl1i * x1r - wl1r * x1i;
    y0i = wl1i * x1i + wl1r * x1r;
    y2r = wl1r * x3r - wl1i * x3i;
    y2i = wl1r * x3i + wl1i * x3r;
    a[j2] = y0r - y2r;
    a[j2 + 1] = y0i - y2i;
    a[j3] = y0r + y2r;
    a[j3 + 1] = y0i + y2i;
    x0r = a[j0 + 2] - a[j2 + 3];
    x0i = a[j0 + 3] + a[j2 + 2];
    x1r = a[j0 + 2] + a[j2 + 3];
    x1i = a[j0 + 3] - a[j2 + 2];
    x2r = a[j1 + 2] - a[j3 + 3];
    x2i = a[j1 + 3] + a[j3 + 2];
    x3r = a[j1 + 2] + a[j3 + 3];
    x3i = a[j1 + 3] - a[j3 + 2];
    y0r = wd1i * x0r - wd1r * x0i;
    y0i = wd1i * x0i + wd1r * x0r;
    y2r = wk1i * x2r - wk1r * x2i;
    y2i = wk1i * x2i + wk1r * x2r;
    a[j0 + 2] = y0r + y2r;
    a[j0 + 3] = y0i + y2i;
    a[j1 + 2] = y0r - y2r;
    a[j1 + 3] = y0i - y2i;
    y0r = wd3i * x1r + wd3r * x1i;
    y0i = wd3i * x1i - wd3r * x1r;
    y2r = wk3i * x3r + wk3r * x3i;
    y2i = wk3i * x3i - wk3r * x3r;
    a[j2 + 2] = y0r + y2r;
    a[j2 + 3] = y0i + y2i;
    a[j3 + 2] = y0r - y2r;
    a[j3 + 3] = y0i - y2i;
}

fn cftfx41(n: usize, a: &mut [f64]) {
    if n == 128 {
        cftf161(a);
        cftf162(&mut a[32..]);
        cftf161(&mut a[64..]);
        cftf161(&mut a[96..]);
    } else {
        cftf081(a);
        cftf082(&mut a[16..]);
        cftf081(&mut a[32..]);
        cftf081(&mut a[48..]);
    }
}

fn cftfx42(n: usize, a: &mut [f64]) {
    if n == 128 {
        cftf161(a);
        cftf162(&mut a[32..]);
        cftf161(&mut a[64..]);
        cftf162(&mut a[96..]);
    } else {
        cftf081(a);
        cftf082(&mut a[16..]);
        cftf081(&mut a[32..]);
        cftf082(&mut a[48..]);
    }
}

fn cftf161(a: &mut [f64]) {
    let wn4r = WR5000;
    let wk1r = WR2500;
    let wk1i = WI2500;
    let mut x0r = a[0] + a[16];
    let mut x0i = a[1] + a[17];
    let mut x1r = a[0] - a[16];
    let mut x1i = a[1] - a[17];
    let mut x2r = a[8] + a[24];
    let mut x2i = a[9] + a[25];
    let mut x3r = a[8] - a[24];
    let mut x3i = a[9] - a[25];
    let y0r = x0r + x2r;
    let y0i = x0i + x2i;
    let y4r = x0r - x2r;
    let y4i = x0i - x2i;
    let y8r = x1r - x3i;
    let y8i = x1i + x3r;
    let y12r = x1r + x3i;
    let y12i = x1i - x3r;
    x0r = a[2] + a[18];
    x0i = a[3] + a[19];
    x1r = a[2] - a[18];
    x1i = a[3] - a[19];
    x2r = a[10] + a[26];
    x2i = a[11] + a[27];
    x3r = a[10] - a[26];
    x3i = a[11] - a[27];
    let y1r = x0r + x2r;
    let y1i = x0i + x2i;
    let y5r = x0r - x2r;
    let y5i = x0i - x2i;
    x0r = x1r - x3i;
    x0i = x1i + x3r;
    let y9r = wk1r * x0r - wk1i * x0i;
    let y9i = wk1r * x0i + wk1i * x0r;
    x0r = x1r + x3i;
    x0i = x1i - x3r;
    let y13r = wk1i * x0r - wk1r * x0i;
    let y13i = wk1i * x0i + wk1r * x0r;
    x0r = a[4] + a[20];
    x0i = a[5] + a[21];
    x1r = a[4] - a[20];
    x1i = a[5] - a[21];
    x2r = a[12] + a[28];
    x2i = a[13] + a[29];
    x3r = a[12] - a[28];
    x3i = a[13] - a[29];
    let y2r = x0r + x2r;
    let y2i = x0i + x2i;
    let y6r = x0r - x2r;
    let y6i = x0i - x2i;
    x0r = x1r - x3i;
    x0i = x1i + x3r;
    let y10r = wn4r * (x0r - x0i);
    let y10i = wn4r * (x0i + x0r);
    x0r = x1r + x3i;
    x0i = x1i - x3r;
    let y14r = wn4r * (x0r + x0i);
    let y14i = wn4r * (x0i - x0r);
    x0r = a[6] + a[22];
    x0i = a[7] + a[23];
    x1r = a[6] - a[22];
    x1i = a[7] - a[23];
    x2r = a[14] + a[30];
    x2i = a[15] + a[31];
    x3r = a[14] - a[30];
    x3i = a[15] - a[31];
    let y3r = x0r + x2r;
    let y3i = x0i + x2i;
    let y7r = x0r - x2r;
    let y7i = x0i - x2i;
    x0r = x1r - x3i;
    x0i = x1i + x3r;
    let y11r = wk1i * x0r - wk1r * x0i;
    let y11i = wk1i * x0i + wk1r * x0r;
    x0r = x1r + x3i;
    x0i = x1i - x3r;
    let y15r = wk1r * x0r - wk1i * x0i;
    let y15i = wk1r * x0i + wk1i * x0r;
    x0r = y12r - y14r;
    x0i = y12i - y14i;
    x1r = y12r + y14r;
    x1i = y12i + y14i;
    x2r = y13r - y15r;
    x2i = y13i - y15i;
    x3r = y13r + y15r;
    x3i = y13i + y15i;
    a[24] = x0r + x2r;
    a[25] = x0i + x2i;
    a[26] = x0r - x2r;
    a[27] = x0i - x2i;
    a[28] = x1r - x3i;
    a[29] = x1i + x3r;
    a[30] = x1r + x3i;
    a[31] = x1i - x3r;
    x0r = y8r + y10r;
    x0i = y8i + y10i;
    x1r = y8r - y10r;
    x1i = y8i - y10i;
    x2r = y9r + y11r;
    x2i = y9i + y11i;
    x3r = y9r - y11r;
    x3i = y9i - y11i;
    a[16] = x0r + x2r;
    a[17] = x0i + x2i;
    a[18] = x0r - x2r;
    a[19] = x0i - x2i;
    a[20] = x1r - x3i;
    a[21] = x1i + x3r;
    a[22] = x1r + x3i;
    a[23] = x1i - x3r;
    x0r = y5r - y7i;
    x0i = y5i + y7r;
    x2r = wn4r * (x0r - x0i);
    x2i = wn4r * (x0i + x0r);
    x0r = y5r + y7i;
    x0i = y5i - y7r;
    x3r = wn4r * (x0r - x0i);
    x3i = wn4r * (x0i + x0r);
    x0r = y4r - y6i;
    x0i = y4i + y6r;
    x1r = y4r + y6i;
    x1i = y4i - y6r;
    a[8] = x0r + x2r;
    a[9] = x0i + x2i;
    a[10] = x0r - x2r;
    a[11] = x0i - x2i;
    a[12] = x1r - x3i;
    a[13] = x1i + x3r;
    a[14] = x1r + x3i;
    a[15] = x1i - x3r;
    x0r = y0r + y2r;
    x0i = y0i + y2i;
    x1r = y0r - y2r;
    x1i = y0i - y2i;
    x2r = y1r + y3r;
    x2i = y1i + y3i;
    x3r = y1r - y3r;
    x3i = y1i - y3i;
    a[0] = x0r + x2r;
    a[1] = x0i + x2i;
    a[2] = x0r - x2r;
    a[3] = x0i - x2i;
    a[4] = x1r - x3i;
    a[5] = x1i + x3r;
    a[6] = x1r + x3i;
    a[7] = x1i - x3r;
}

fn cftf162(a: &mut [f64]) {
    let wn4r = WR5000;
    let wk1r = WR1250;
    let wk1i = WI1250;
    let wk2r = WR2500;
    let wk2i = WI2500;
    let wk3r = WR3750;
    let wk3i = WI3750;
    let mut x1r = a[0] - a[17];
    let mut x1i = a[1] + a[16];
    let mut x0r = a[8] - a[25];
    let mut x0i = a[9] + a[24];
    let mut x2r = wn4r * (x0r - x0i);
    let mut x2i = wn4r * (x0i + x0r);
    let y0r = x1r + x2r;
    let y0i = x1i + x2i;
    let y4r = x1r - x2r;
    let y4i = x1i - x2i;
    x1r = a[0] + a[17];
    x1i = a[1] - a[16];
    x0r = a[8] + a[25];
    x0i = a[9] - a[24];
    x2r = wn4r * (x0r - x0i);
    x2i = wn4r * (x0i + x0r);
    let y8r = x1r - x2i;
    let y8i = x1i + x2r;
    let y12r = x1r + x2i;
    let y12i = x1i - x2r;
    x0r = a[2] - a[19];
    x0i = a[3] + a[18];
    x1r = wk1r * x0r - wk1i * x0i;
    x1i = wk1r * x0i + wk1i * x0r;
    x0r = a[10] - a[27];
    x0i = a[11] + a[26];
    x2r = wk3i * x0r - wk3r * x0i;
    x2i = wk3i * x0i + wk3r * x0r;
    let y1r = x1r + x2r;
    let y1i = x1i + x2i;
    let y5r = x1r - x2r;
    let y5i = x1i - x2i;
    x0r = a[2] + a[19];
    x0i = a[3] - a[18];
    x1r = wk3r * x0r - wk3i * x0i;
    x1i = wk3r * x0i + wk3i * x0r;
    x0r = a[10] + a[27];
    x0i = a[11] - a[26];
    x2r = wk1r * x0r + wk1i * x0i;
    x2i = wk1r * x0i - wk1i * x0r;
    let y9r = x1r - x2r;
    let y9i = x1i - x2i;
    let y13r = x1r + x2r;
    let y13i = x1i + x2i;
    x0r = a[4] - a[21];
    x0i = a[5] + a[20];
    x1r = wk2r * x0r - wk2i * x0i;
    x1i = wk2r * x0i + wk2i * x0r;
    x0r = a[12] - a[29];
    x0i = a[13] + a[28];
    x2r = wk2i * x0r - wk2r * x0i;
    x2i = wk2i * x0i + wk2r * x0r;
    let y2r = x1r + x2r;
    let y2i = x1i + x2i;
    let y6r = x1r - x2r;
    let y6i = x1i - x2i;
    x0r = a[4] + a[21];
    x0i = a[5] - a[20];
    x1r = wk2i * x0r - wk2r * x0i;
    x1i = wk2i * x0i + wk2r * x0r;
    x0r = a[12] + a[29];
    x0i = a[13] - a[28];
    x2r = wk2r * x0r - wk2i * x0i;
    x2i = wk2r * x0i + wk2i * x0r;
    let y10r = x1r - x2r;
    let y10i = x1i - x2i;
    let y14r = x1r + x2r;
    let y14i = x1i + x2i;
    x0r = a[6] - a[23];
    x0i = a[7] + a[22];
    x1r = wk3r * x0r - wk3i * x0i;
    x1i = wk3r * x0i + wk3i * x0r;
    x0r = a[14] - a[31];
    x0i = a[15] + a[30];
    x2r = wk1i * x0r - wk1r * x0i;
    x2i = wk1i * x0i + wk1r * x0r;
    let y3r = x1r + x2r;
    let y3i = x1i + x2i;
    let y7r = x1r - x2r;
    let y7i = x1i - x2i;
    x0r = a[6] + a[23];
    x0i = a[7] - a[22];
    x1r = wk1i * x0r + wk1r * x0i;
    x1i = wk1i * x0i - wk1r * x0r;
    x0r = a[14] + a[31];
    x0i = a[15] - a[30];
    x2r = wk3i * x0r - wk3r * x0i;
    x2i = wk3i * x0i + wk3r * x0r;
    let y11r = x1r + x2r;
    let y11i = x1i + x2i;
    let y15r = x1r - x2r;
    let y15i = x1i - x2i;
    x1r = y0r + y2r;
    x1i = y0i + y2i;
    x2r = y1r + y3r;
    x2i = y1i + y3i;
    a[0] = x1r + x2r;
    a[1] = x1i + x2i;
    a[2] = x1r - x2r;
    a[3] = x1i - x2i;
    x1r = y0r - y2r;
    x1i = y0i - y2i;
    x2r = y1r - y3r;
    x2i = y1i - y3i;
    a[4] = x1r - x2i;
    a[5] = x1i + x2r;
    a[6] = x1r + x2i;
    a[7] = x1i - x2r;
    x1r = y4r - y6i;
    x1i = y4i + y6r;
    x0r = y5r - y7i;
    x0i = y5i + y7r;
    x2r = wn4r * (x0r - x0i);
    x2i = wn4r * (x0i + x0r);
    a[8] = x1r + x2r;
    a[9] = x1i + x2i;
    a[10] = x1r - x2r;
    a[11] = x1i - x2i;
    x1r = y4r + y6i;
    x1i = y4i - y6r;
    x0r = y5r + y7i;
    x0i = y5i - y7r;
    x2r = wn4r * (x0r - x0i);
    x2i = wn4r * (x0i + x0r);
    a[12] = x1r - x2i;
    a[13] = x1i + x2r;
    a[14] = x1r + x2i;
    a[15] = x1i - x2r;
    x1r = y8r + y10r;
    x1i = y8i + y10i;
    x2r = y9r - y11r;
    x2i = y9i - y11i;
    a[16] = x1r + x2r;
    a[17] = x1i + x2i;
    a[18] = x1r - x2r;
    a[19] = x1i - x2i;
    x1r = y8r - y10r;
    x1i = y8i - y10i;
    x2r = y9r + y11r;
    x2i = y9i + y11i;
    a[20] = x1r - x2i;
    a[21] = x1i + x2r;
    a[22] = x1r + x2i;
    a[23] = x1i - x2r;
    x1r = y12r - y14i;
    x1i = y12i + y14r;
    x0r = y13r + y15i;
    x0i = y13i - y15r;
    x2r = wn4r * (x0r - x0i);
    x2i = wn4r * (x0i + x0r);
    a[24] = x1r + x2r;
    a[25] = x1i + x2i;
    a[26] = x1r - x2r;
    a[27] = x1i - x2i;
    x1r = y12r + y14i;
    x1i = y12i - y14r;
    x0r = y13r - y15i;
    x0i = y13i + y15r;
    x2r = wn4r * (x0r - x0i);
    x2i = wn4r * (x0i + x0r);
    a[28] = x1r - x2i;
    a[29] = x1i + x2r;
    a[30] = x1r + x2i;
    a[31] = x1i - x2r;
}

fn cftf081(a: &mut [f64]) {
    let wn4r = WR5000;
    let mut x0r = a[0] + a[8];
    let mut x0i = a[1] + a[9];
    let mut x1r = a[0] - a[8];
    let mut x1i = a[1] - a[9];
    let mut x2r = a[4] + a[12];
    let mut x2i = a[5] + a[13];
    let mut x3r = a[4] - a[12];
    let mut x3i = a[5] - a[13];
    let y0r = x0r + x2r;
    let y0i = x0i + x2i;
    let y2r = x0r - x2r;
    let y2i = x0i - x2i;
    let y1r = x1r - x3i;
    let y1i = x1i + x3r;
    let y3r = x1r + x3i;
    let y3i = x1i - x3r;
    x0r = a[2] + a[10];
    x0i = a[3] + a[11];
    x1r = a[2] - a[10];
    x1i = a[3] - a[11];
    x2r = a[6] + a[14];
    x2i = a[7] + a[15];
    x3r = a[6] - a[14];
    x3i = a[7] - a[15];
    let y4r = x0r + x2r;
    let y4i = x0i + x2i;
    let y6r = x0r - x2r;
    let y6i = x0i - x2i;
    x0r = x1r - x3i;
    x0i = x1i + x3r;
    x2r = x1r + x3i;
    x2i = x1i - x3r;
    let y5r = wn4r * (x0r - x0i);
    let y5i = wn4r * (x0r + x0i);
    let y7r = wn4r * (x2r - x2i);
    let y7i = wn4r * (x2r + x2i);
    a[8] = y1r + y5r;
    a[9] = y1i + y5i;
    a[10] = y1r - y5r;
    a[11] = y1i - y5i;
    a[12] = y3r - y7i;
    a[13] = y3i + y7r;
    a[14] = y3r + y7i;
    a[15] = y3i - y7r;
    a[0] = y0r + y4r;
    a[1] = y0i + y4i;
    a[2] = y0r - y4r;
    a[3] = y0i - y4i;
    a[4] = y2r - y6i;
    a[5] = y2i + y6r;
    a[6] = y2r + y6i;
    a[7] = y2i - y6r;
}

fn cftf082(a: &mut [f64]) {
    let wn4r = WR5000;
    let wk1r = WR2500;
    let wk1i = WI2500;
    let y0r = a[0] - a[9];
    let y0i = a[1] + a[8];
    let y1r = a[0] + a[9];
    let y1i = a[1] - a[8];
    let mut x0r = a[4] - a[13];
    let mut x0i = a[5] + a[12];
    let y2r = wn4r * (x0r - x0i);
    let y2i = wn4r * (x0i + x0r);
    x0r = a[4] + a[13];
    x0i = a[5] - a[12];
    let y3r = wn4r * (x0r - x0i);
    let y3i = wn4r * (x0i + x0r);
    x0r = a[2] - a[11];
    x0i = a[3] + a[10];
    let y4r = wk1r * x0r - wk1i * x0i;
    let y4i = wk1r * x0i + wk1i * x0r;
    x0r = a[2] + a[11];
    x0i = a[3] - a[10];
    let y5r = wk1i * x0r - wk1r * x0i;
    let y5i = wk1i * x0i + wk1r * x0r;
    x0r = a[6] - a[15];
    x0i = a[7] + a[14];
    let y6r = wk1i * x0r - wk1r * x0i;
    let y6i = wk1i * x0i + wk1r * x0r;
    x0r = a[6] + a[15];
    x0i = a[7] - a[14];
    let y7r = wk1r * x0r - wk1i * x0i;
    let y7i = wk1r * x0i + wk1i * x0r;
    x0r = y0r + y2r;
    x0i = y0i + y2i;
    let mut x1r = y4r + y6r;
    let mut x1i = y4i + y6i;
    a[0] = x0r + x1r;
    a[1] = x0i + x1i;
    a[2] = x0r - x1r;
    a[3] = x0i - x1i;
    x0r = y0r - y2r;
    x0i = y0i - y2i;
    x1r = y4r - y6r;
    x1i = y4i - y6i;
    a[4] = x0r - x1i;
    a[5] = x0i + x1r;
    a[6] = x0r + x1i;
    a[7] = x0i - x1r;
    x0r = y1r - y3i;
    x0i = y1i + y3r;
    x1r = y5r - y7r;
    x1i = y5i - y7i;
    a[8] = x0r + x1r;
    a[9] = x0i + x1i;
    a[10] = x0r - x1r;
    a[11] = x0i - x1i;
    x0r = y1r + y3i;
    x0i = y1i - y3r;
    x1r = y5r + y7r;
    x1i = y5i + y7i;
    a[12] = x0r - x1i;
    a[13] = x0i + x1r;
    a[14] = x0r + x1i;
    a[15] = x0i - x1r;
}

fn cftf040(a: &mut [f64]) {
    let x0r = a[0] + a[4];
    let x0i = a[1] + a[5];
    let x1r = a[0] - a[4];
    let x1i = a[1] - a[5];
    let x2r = a[2] + a[6];
    let x2i = a[3] + a[7];
    let x3r = a[2] - a[6];
    let x3i = a[3] - a[7];
    a[0] = x0r + x2r;
    a[1] = x0i + x2i;
    a[4] = x0r - x2r;
    a[5] = x0i - x2i;
    a[2] = x1r - x3i;
    a[3] = x1i + x3r;
    a[6] = x1r + x3i;
    a[7] = x1i - x3r;
}

fn cftb040(a: &mut [f64]) {
    let x0r = a[0] + a[4];
    let x0i = a[1] + a[5];
    let x1r = a[0] - a[4];
    let x1i = a[1] - a[5];
    let x2r = a[2] + a[6];
    let x2i = a[3] + a[7];
    let x3r = a[2] - a[6];
    let x3i = a[3] - a[7];
    a[0] = x0r + x2r;
    a[1] = x0i + x2i;
    a[4] = x0r - x2r;
    a[5] = x0i - x2i;
    a[2] = x1r + x3i;
    a[3] = x1i - x3r;
    a[6] = x1r - x3i;
    a[7] = x1i + x3r;
}

fn cftx020(a: &mut [f64]) {
    let x0r = a[0] - a[2];
    let x0i = a[1] - a[3];
    a[0] += a[2];
    a[1] += a[3];
    a[2] = x0r;
    a[3] = x0i;
}

fn rftfsub(n: usize, a: &mut [f64]) {
    let ec = 2. * FRAC_PI_2 / (n as f64);
    let mut wkr = 0f64;
    let mut wki = 0f64;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1. - 2. * wdr;
    let w1i = 2. * wdi;
    let ss = 2. * w1i;
    let mut i = n >> 1;
    let mut i0;
    let mut k;
    let mut xr;
    let mut xi;
    let mut yr;
    let mut yi;

    loop {
        i0 = i - 4 * RDFT_LOOP_DIV;
        if i0 < 4 {
            i0 = 4
        }
        for j in (i0..=(i - 4)).rev().step_by(4) {
            k = n - j;
            xr = a[j + 2] - a[k - 2];
            xi = a[j + 3] + a[k - 1];
            yr = wdr * xr - wdi * xi;
            yi = wdr * xi + wdi * xr;
            a[j + 2] -= yr;
            a[j + 3] -= yi;
            a[k - 2] += yr;
            a[k - 1] -= yi;
            wkr += ss * wdi;
            wki += ss * (0.5 - wdr);
            xr = a[j] - a[k];
            xi = a[j + 1] + a[k + 1];
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            a[j] -= yr;
            a[j + 1] -= yi;
            a[k] += yr;
            a[k + 1] -= yi;
            wdr += ss * wki;
            wdi += ss * (0.5 - wkr);
        }
        if i0 == 4 {
            break;
        }
        wkr = 0.5 * (ec * i0 as f64).sin();
        wki = 0.5 * (ec * i0 as f64).cos();
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
    xr = a[2] - a[n - 2];
    xi = a[3] + a[n - 1];
    yr = wdr * xr + wdi * xi;
    yi = wdr * xi - wdi * xr;
    a[2] -= yr;
    a[3] -= yi;
    a[n - 2] += yr;
    a[n - 1] -= yi;
}

fn rftbsub(n: usize, a: &mut [f64]) {
    let ec = 2. * FRAC_PI_2 / (n as f64);
    let mut wkr = 0.;
    let mut wki = 0.;
    let mut wdi = ec.cos();
    let mut wdr = ec.sin();
    wdi *= wdr;
    wdr *= wdr;
    let w1r = 1. - 2. * wdr;
    let w1i = 2. * wdi;
    let ss = 2. * w1i;
    let mut xr;
    let mut xi;
    let mut yr;
    let mut yi;
    let mut i0;
    let mut k;
    let mut i = n >> 1;
    loop {
        i0 = i - 4 * RDFT_LOOP_DIV;
        if i0 < 4 {
            i0 = 4;
        }
        for j in (i0..(i - 4)).rev().step_by(4) {
            k = n - j;
            xr = a[j + 2] - a[k - 2];
            xi = a[j + 3] + a[k - 1];
            yr = wdr * xr + wdi * xi;
            yi = wdr * xi - wdi * xr;
            a[j + 2] -= yr;
            a[j + 3] -= yi;
            a[k - 2] += yr;
            a[k - 1] -= yi;
            wkr += ss * wdi;
            wki += ss * (0.5 - wdr);
            xr = a[j] - a[k];
            xi = a[j + 1] + a[k + 1];
            yr = wkr * xr + wki * xi;
            yi = wkr * xi - wki * xr;
            a[j] -= yr;
            a[j + 1] -= yi;
            a[k] += yr;
            a[k + 1] -= yi;
            wdr += ss * wki;
            wdi += ss * (0.5 - wkr);
        }
        if i0 == 4 {
            break;
        }
        wkr = 0.5 * (ec * i0 as f64).sin();
        wki = 0.5 * (ec * i0 as f64).cos();
        wdr = 0.5 - (wkr * w1r - wki * w1i);
        wdi = wkr * w1i + wki * w1r;
        wkr = 0.5 - wkr;
        i = i0;
    }
    xr = a[2] - a[n - 2];
    xi = a[3] + a[n - 1];
    yr = wdr * xr + wdi * xi;
    yi = wdr * xi - wdi * xr;
    a[2] -= yr;
    a[3] -= yi;
    a[n - 2] += yr;
    a[n - 1] -= yi;
}

fn dctsub(n: usize, a: &mut [f64]) {
    let ec = FRAC_PI_2 / (n as f64);
    let mut wkr = 0.5;
    let mut wki = 0.5;
    let w1r = ec.cos();
    let w1i = ec.sin();
    let mut wdr = 0.5 * (w1r - w1i);
    let mut wdi = 0.5 * (w1r + w1i);
    let ss = 2. * w1i;
    let m = n >> 1;
    let mut i = 0;
    let mut k;
    let mut i0;
    let mut xr;
    let mut xi;
    let mut yr;
    let mut yi;

    loop {
        i0 = i + 2 * DCST_LOOP_DIV;
        if i0 > m - 2 {
            i0 = m - 2;
        }
        for j in ((i + 2)..=i0).step_by(2) {
            k = n - j;
            xr = wdi * a[j - 1] - wdr * a[k + 1];
            xi = wdr * a[j - 1] + wdi * a[k + 1];
            wkr -= ss * wdi;
            wki += ss * wdr;
            yr = wki * a[j] - wkr * a[k];
            yi = wkr * a[j] + wki * a[k];
            wdr -= ss * wki;
            wdi += ss * wkr;
            a[k + 1] = xr;
            a[k] = yr;
            a[j - 1] = xi;
            a[j] = yi;
        }
        if i0 == m - 2 {
            break;
        }
        wdr = (ec * i0 as f64).cos();
        wdi = (ec * i0 as f64).sin();
        wkr = 0.5 * (wdr - wdi);
        wki = 0.5 * (wdr + wdi);
        wdr = wkr * w1r - wki * w1i;
        wdi = wkr * w1i + wki * w1r;
        i = i0;
    }

    xr = wdi * a[m - 1] - wdr * a[m + 1];
    a[m - 1] = wdr * a[m - 1] + wdi * a[m + 1];
    a[m + 1] = xr;
    a[m] *= wki + ss * wdr;
}

fn dstsub(n: usize, a: &mut [f64]) {
    let ec = FRAC_PI_2 / (n as f64);
    let mut wkr = 0.5;
    let mut wki = 0.5;
    let w1r = ec.cos();
    let w1i = ec.sin();
    let mut wdr = 0.5 * (w1r - w1i);
    let mut wdi = 0.5 * (w1r + w1i);
    let ss = 2. * w1i;
    let m = n >> 1;
    let mut i = 0;
    let mut k;
    let mut i0;
    let mut xr;
    let mut xi;
    let mut yr;
    let mut yi;

    loop {
        i0 = i + 2 * DCST_LOOP_DIV;
        if i0 > m - 2 {
            i0 = m - 2;
        }
        for j in ((i + 2)..=i0).step_by(2) {
            k = n - j;
            xr = wdi * a[k + 1] - wdr * a[j - 1];
            xi = wdr * a[k + 1] + wdi * a[j - 1];
            wkr -= ss * wdi;
            wki += ss * wdr;
            yr = wki * a[k] - wkr * a[j];
            yi = wkr * a[k] + wki * a[j];
            wdr -= ss * wki;
            wdi += ss * wkr;
            a[j - 1] = xr;
            a[j] = yr;
            a[k + 1] = xi;
            a[k] = yi;
        }
        if i0 == m - 2 {
            break;
        }
        wdr = (ec * i0 as f64).cos();
        wdi = (ec * i0 as f64).sin();
        wkr = 0.5 * (wdr - wdi);
        wki = 0.5 * (wdr + wdi);
        wdr = wkr * w1r - wki * w1i;
        wdi = wkr * w1i + wki * w1r;
        i = i0;
    }
    xr = wdi * a[m + 1] - wdr * a[m - 1];
    a[m + 1] = wdr * a[m + 1] + wdi * a[m - 1];
    a[m - 1] = xr;
    a[m] *= wki + ss * wdr;
}

fn dctsub4(n: usize, a: &mut [f64]) {
    let wki = WR5000;
    let m = n >> 1;

    if m == 2 {
        let wdr = wki * WI2500;
        let wdi = wki * WR2500;
        let xr = wdi * a[1] - wdr * a[3];
        a[1] = wdr * a[1] + wdi * a[3];
        a[3] = xr;
    }
    a[m] *= wki;
}

fn dstsub4(n: usize, a: &mut [f64]) {
    let wki = WR5000;
    let m = n >> 1;
    if m == 2 {
        let wdr = wki * WI2500;
        let wdi = wki * WR2500;
        let xr = wdi * a[3] - wdr * a[1];
        a[3] = wdr * a[3] + wdi * a[1];
        a[1] = xr;
    }
    a[m] *= wki;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_cdft_roundtrip(nfft: usize) {
        let mut a = vec![0.0f64; nfft + 2];
        // Fill test data
        for i in 0..nfft {
            a[i + 1] = ((i as i32 - nfft as i32 / 2) % 20) as f64;
        }
        let original: Vec<f64> = a[1..=nfft].to_vec();

        // Forward FFT
        cdft(nfft, 1, &mut a[1..]);
        // Inverse FFT
        cdft(nfft, -1, &mut a[1..]);

        // Scale by 2/nfft
        let scale = 2.0 / nfft as f64;
        for v in &mut a[1..=nfft] {
            *v *= scale;
        }

        // Compare with original
        let mut max_diff = 0.0f64;
        for (i, (&orig, &result)) in original.iter().zip(a[1..=nfft].iter()).enumerate() {
            let diff = (orig - result).abs();
            if diff > max_diff { max_diff = diff; }
        }
        assert!(max_diff < 1e-10, "FFT roundtrip failed for nfft={}: max_diff={}", nfft, max_diff);
    }

    #[test] fn test_cdft_roundtrip_4() { test_cdft_roundtrip(4); }
    #[test] fn test_cdft_roundtrip_8() { test_cdft_roundtrip(8); }
    #[test] fn test_cdft_roundtrip_16() { test_cdft_roundtrip(16); }
    #[test] fn test_cdft_roundtrip_32() { test_cdft_roundtrip(32); }
}
