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
    pub fn imul(&mut self, n: usize, radix: i32, in1: Option<&Self>, mut in2: i32) {
        let (sgn1, exp1) = match in1 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let digits1 = in1.map(|r| &*r.digits);
        match in2.cmp(&0) {
            Ordering::Greater => self.sign = sgn1,
            Ordering::Less => {
                self.sign = -sgn1;
                in2 = -in2;
            }
            Ordering::Equal => self.sign = 0,
        }
        unsgn_imul(
            n,
            radix as f64,
            exp1,
            digits1,
            in2 as f64,
            &mut self.exp,
            &mut self.digits,
        );
        if self.sign == 0 {
            self.exp = 0;
        }
    }

    pub fn idiv(&mut self, n: usize, radix: i32, in1: Option<&Self>, mut in2: i32) -> i8 {
        let (sgn1, exp1) = match in1 {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let digits1 = in1.map(|r| &*r.digits);

        match in2.cmp(&0) {
            Ordering::Greater => self.sign = sgn1,
            Ordering::Less => {
                self.sign = -sgn1;
                in2 = -in2;
            }
            Ordering::Equal => return -1,
        }
        if sgn1 == 0 {
            self.load_0(n, radix);
            return 0;
        }
        unsgn_idiv(
            n,
            radix as f64,
            exp1,
            digits1,
            in2 as f64,
            &mut self.exp,
            &mut self.digits,
        );
        0
    }

    pub fn idiv_2(&mut self, n: usize, radix: i32, input: Option<&Self>) {
        let (insgn, inexp) = match input {
            Some(r) => (r.sign, r.exp),
            None => (self.sign, self.exp),
        };
        let in_digits = input.map(|r| &*r.digits);

        macro_rules! read {
            ($src:expr, $idx:expr) => {
                if let Some(s) = $src {
                    s[$idx] as i32
                } else {
                    self.digits[$idx] as i32
                }
            };
        }

        self.sign = insgn;
        let shift = if read!(in_digits, 0) == 1 { 1 } else { 0 };
        self.exp = inexp - shift as i32;
        let mut carry = -(shift as i32);
        for j in 0..n - shift {
            let ix = read!(in_digits, j + shift) + (radix & carry);
            carry = -(ix & 1);
            self.digits[j] = (ix >> 1) as DgtInt;
        }
        if shift > 0 {
            self.digits[n - 1] = ((radix & carry) >> 1) as DgtInt;
        }
    }
}

fn unsgn_imul(
    n: usize,
    dradix: f64,
    exp1: i32,
    digits1: Option<&[DgtInt]>,
    din2: f64,
    out_exp: &mut i32,
    out_digits: &mut [DgtInt],
) {
    let d1_radix = 1f64 / dradix;
    let mut carry = 0;

    macro_rules! read {
        ($src:expr, $idx:expr) => {
            if let Some(s) = $src {
                s[$idx] as i32
            } else {
                out_digits[$idx] as i32
            }
        };
    }

    for j in (0..n).rev() {
        let x = din2 * read!(digits1, j) as f64 + carry as f64 + 0.5;
        carry = (d1_radix * x) as i32;
        out_digits[j] = (x - dradix * carry as f64) as DgtInt;
    }
    let mut shift = 0;
    let mut x = carry as f64 + 0.5;
    while x > 1f64 {
        x *= d1_radix;
        shift += 1;
    }
    *out_exp = exp1 + shift as i32;
    if shift > 0 {
        while shift > n {
            carry = (d1_radix * carry as f64 + 0.5) as i32;
            shift -= 1;
        }
        out_digits.copy_within(0..(n - shift), shift);
        for out_digit in out_digits[0..shift].iter_mut().rev() {
            x = carry as f64 + 0.5;
            carry = (d1_radix * x) as i32;
            *out_digit = (x - dradix * carry as f64) as DgtInt;
        }
    }
}

fn unsgn_idiv(
    n: usize,
    dradix: f64,
    exp1: i32,
    digits1: Option<&[DgtInt]>,
    din2: f64,
    out_exp: &mut i32,
    out_digits: &mut [DgtInt],
) {
    let d1_in2 = 1f64 / din2;
    let mut shift = 0;
    let mut x = 0f64;

    macro_rules! read {
        ($src:expr, $idx:expr) => {
            if let Some(s) = $src {
                s[$idx] as i32
            } else {
                out_digits[$idx] as i32
            }
        };
    }

    loop {
        x *= dradix;
        if shift <= n {
            x += read!(digits1, shift) as f64;
        }
        shift += 1;
        if x >= (din2 - 0.5) {
            break;
        }
    }
    x += 0.5;
    let mut ix = (d1_in2 * x) as i32;
    let mut carry = (x - din2 * ix as f64) as i32;
    out_digits[0] = ix as DgtInt;
    shift -= 1;
    *out_exp = exp1 - (shift as i32);
    if shift >= n {
        shift = n - 1;
    }
    for j in 1..(n - shift) {
        x = read!(digits1, j + shift) as f64 + dradix * carry as f64 + 0.5;
        ix = (d1_in2 * x) as i32;
        carry = (x - din2 * ix as f64) as i32;
        out_digits[j] = ix as DgtInt;
    }
    for j in (n - shift)..n {
        x = dradix * carry as f64 + 0.5;
        ix = (d1_in2 * x) as i32;
        carry = (x - din2 * ix as f64) as i32;
        out_digits[j] = ix as DgtInt;
    }
}
