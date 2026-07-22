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

use super::super::DgtInt;
use super::DgtIntBuffer;

impl DgtIntBuffer {
    pub fn cmp(&self, n: usize, _radix: i32, in2: &Self) -> i8 {
        match self.sign.cmp(&in2.sign) {
            Ordering::Greater => 1,
            Ordering::Less => -1,
            Ordering::Equal => {
                self.sign
                    * unsgn_cmp(
                        n,
                        self.exp,
                        Some(&self.digits),
                        in2.exp,
                        Some(&in2.digits),
                        &self.digits,
                    )
            }
        }
    }

    pub fn add(&mut self, n: usize, radix: i32, in1: Option<&Self>, in2: Option<&Self>) {
        let (sgn1, exp1) = match in1 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let (sgn2, exp2) = match in2 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };

        let mut expdif = exp1 - exp2;
        let mut outexp = if expdif < 0 { exp2 } else { exp1 };
        let mut outsgn = sgn1 * sgn2;

        let digits1 = in1.map(|r| &*r.digits);
        let digits2 = in2.map(|r| &*r.digits);
        let out_digits = &mut self.digits;

        if outsgn >= 0 {
            outsgn = if outsgn > 0 {
                sgn1
            } else {
                outexp = exp1 + exp2;
                expdif = 0;
                sgn1 + sgn2
            };
            outexp += if expdif >= 0 {
                unexp_add(n, radix, expdif as usize, digits1, digits2, out_digits)
            } else {
                unexp_add(n, radix, (-expdif) as usize, digits2, digits1, out_digits)
            };
        } else {
            outsgn = unsgn_cmp(n, exp1, digits1, exp2, digits2, out_digits);
            expdif = if outsgn >= 0 {
                unexp_sub(n, radix, expdif as usize, digits1, digits2, out_digits) as i32
            } else {
                unexp_sub(n, radix, (-expdif) as usize, digits2, digits1, out_digits) as i32
            };
            outexp -= expdif;
            outsgn *= sgn1;
            if expdif == n as i32 {
                outsgn = 0;
            }
        }
        if outsgn == 0 {
            outexp = 0;
        }
        self.sign = outsgn;
        self.exp = outexp;
    }

    pub fn sub(&mut self, n: usize, radix: i32, in1: Option<&Self>, in2: Option<&Self>) {
        let (sgn1, exp1) = match in1 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let (sgn2, exp2) = match in2 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };

        let mut expdif = exp1 - exp2;
        let mut outexp = if expdif < 0 { exp2 } else { exp1 };
        let mut outsgn = sgn1 * sgn2;

        let digits1 = in1.map(|r| &*r.digits);
        let digits2 = in2.map(|r| &*r.digits);
        let out_digits = &mut self.digits;

        if outsgn <= 0 {
            outsgn = if outsgn < 0 {
                sgn1
            } else {
                outexp = exp1 + exp2;
                expdif = 0;
                sgn1 - sgn2
            };
            outexp += if expdif >= 0 {
                unexp_add(n, radix, expdif as usize, digits1, digits2, out_digits)
            } else {
                unexp_add(n, radix, (-expdif) as usize, digits2, digits1, out_digits)
            }
        } else {
            outsgn = unsgn_cmp(n, exp1, digits1, exp2, digits2, out_digits);
            expdif = if outsgn >= 0 {
                unexp_sub(n, radix, expdif as usize, digits1, digits2, out_digits) as i32
            } else {
                unexp_sub(n, radix, (-expdif) as usize, digits2, digits1, out_digits) as i32
            };
            outexp -= expdif;
            outsgn *= sgn1;
            if expdif == n as i32 {
                outsgn = 0
            }
        }
        if outsgn == 0 {
            outexp = 0;
        }
        self.sign = outsgn;
        self.exp = outexp;
    }
}

fn unsgn_cmp(
    n: usize,
    exp1: i32,
    digits1: Option<&[DgtInt]>,
    exp2: i32,
    digits2: Option<&[DgtInt]>,
    fallback: &[DgtInt],
) -> i8 {
    match exp1.cmp(&exp2) {
        Ordering::Greater => 1,
        Ordering::Less => -1,
        Ordering::Equal => {
            for i in 0..n {
                let digit1 = if let Some(s) = digits1 {
                    s[i] as i32
                } else {
                    fallback[i] as i32
                };
                let digit2 = if let Some(s) = digits2 {
                    s[i] as i32
                } else {
                    fallback[i] as i32
                };
                match digit1.cmp(&digit2) {
                    Ordering::Greater => return 1,
                    Ordering::Less => return -1,
                    Ordering::Equal => continue,
                }
            }
            0
        }
    }
}

fn unexp_add(
    n: usize,
    radix: i32,
    expdif: usize,
    in1: Option<&[DgtInt]>,
    in2: Option<&[DgtInt]>,
    out: &mut [DgtInt],
) -> i32 {
    let expdif = expdif.min(n);
    let mut carry = 0;

    macro_rules! read {
        ($src:expr, $idx:expr) => {
            if let Some(s) = $src {
                s[$idx] as i32
            } else {
                out[$idx] as i32
            }
        };
    }

    if expdif == 0 && read!(in1, 0) + read!(in2, 0) >= radix {
        let mut x = read!(in1, n - 1) + read!(in2, n - 1);
        carry = if x >= radix { 1 } else { 0 };
        for j in (1..n).rev() {
            x = read!(in1, j - 1) + read!(in2, j - 1) + carry;
            carry = if x >= radix { 1 } else { 0 };
            out[j] = (x - carry * radix) as DgtInt;
        }
        out[0] = carry as DgtInt;
    } else {
        for j in (expdif..n).rev() {
            let x = read!(in1, j) + read!(in2, j - expdif) + carry;
            carry = if x >= radix { 1 } else { 0 };
            out[j] = (x - carry * radix) as DgtInt;
        }
        for j in (0..expdif).rev() {
            let x = read!(in1, j) + carry;
            carry = if x >= radix { 1 } else { 0 };
            out[j] = (x - carry * radix) as DgtInt;
        }
        if carry != 0 {
            out.copy_within(0..(n - 1), 1);
            out[0] = carry as DgtInt
        }
    }
    carry
}

fn unexp_sub(
    n: usize,
    radix: i32,
    expdif: usize,
    in1: Option<&[DgtInt]>,
    in2: Option<&[DgtInt]>,
    out: &mut [DgtInt],
) -> usize {
    let expdif = expdif.min(n);
    let mut borrow = 0;

    macro_rules! read {
        ($src:expr, $idx:expr) => {
            if let Some(s) = $src {
                s[$idx] as i32
            } else {
                out[$idx] as i32
            }
        };
    }

    for j in (expdif..n).rev() {
        let x = read!(in1, j) - read!(in2, j - expdif) - borrow;
        borrow = if x < 0 {
            out[j] = (x + radix) as DgtInt;
            1
        } else {
            out[j] = x as DgtInt;
            0
        };
    }
    for j in (0..expdif).rev() {
        let x = read!(in1, j) - borrow;
        borrow = if x < 0 {
            out[j] = (x + radix) as DgtInt;
            1
        } else {
            out[j] = x as DgtInt;
            0
        };
    }

    let ncancel = (0..n).take_while(|&i| out[i] == 0).count();
    if ncancel > 0 && ncancel < n {
        out.copy_within(ncancel.., 0);
        out[(n - ncancel)..n].fill(0);
    }
    ncancel
}
