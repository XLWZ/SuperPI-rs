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
        let sgn1 = in1.map_or(self.sign, |r| r.sign);
        let exp1 = in1.map_or(self.exp, |r| r.exp);
        // Resolve input pointer once — when None, read from self.
        let p1 = in1.map_or(self.digits.as_ptr(), |r| r.digits.as_ptr());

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
            p1,
            in2 as f64,
            &mut self.exp,
            self.digits.as_mut_ptr(),
        );
        if self.sign == 0 {
            self.exp = 0;
        }
    }

    pub fn idiv(&mut self, n: usize, radix: i32, in1: Option<&Self>, mut in2: i32) -> i8 {
        let sgn1 = in1.map_or(self.sign, |r| r.sign);
        let exp1 = in1.map_or(self.exp, |r| r.exp);
        let p1 = in1.map_or(self.digits.as_ptr(), |r| r.digits.as_ptr());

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
            p1,
            in2 as f64,
            &mut self.exp,
            self.digits.as_mut_ptr(),
        );
        0
    }

    pub fn idiv_2(&mut self, n: usize, radix: i32, input: Option<&Self>) {
        let insgn = input.map_or(self.sign, |r| r.sign);
        let inexp = input.map_or(self.exp, |r| r.exp);
        let p_in = input.map_or(self.digits.as_ptr(), |r| r.digits.as_ptr());
        let p_out = self.digits.as_mut_ptr();

        self.sign = insgn;
        // Safety: p_in and p_out are valid for n elements.
        // Reverse iteration means aliasing is safe.
        let shift = unsafe { if *p_in.add(0) == 1 { 1 } else { 0 } };
        self.exp = inexp - shift as i32;
        let mut carry = -(shift as i32);
        unsafe {
            for j in 0..n - shift {
                let ix = *p_in.add(j + shift) as i32 + (radix & carry);
                carry = -(ix & 1);
                *p_out.add(j) = (ix >> 1) as DgtInt;
            }
            if shift > 0 {
                *p_out.add(n - 1) = ((radix & carry) >> 1) as DgtInt;
            }
        }
    }
}

/// Multiply unsigned digit array by a scalar.
/// Uses raw pointers — callers guarantee p_in/p_out point to n valid elements.
fn unsgn_imul(
    n: usize,
    dradix: f64,
    exp1: i32,
    p_in: *const DgtInt,
    din2: f64,
    out_exp: &mut i32,
    p_out: *mut DgtInt,
) {
    let d1_radix = 1f64 / dradix;
    let mut carry: i32 = 0;

    unsafe {
        for j in (0..n).rev() {
            let x = din2 * (*p_in.add(j) as i32) as f64 + carry as f64 + 0.5;
            carry = super::fp_to_i32(d1_radix * x);
            *p_out.add(j) = super::fp_to_i16(x - dradix * carry as f64);
        }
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
            carry = super::fp_to_i32(d1_radix * carry as f64 + 0.5);
            shift -= 1;
        }
        unsafe {
            // manual shift-right: move digits[0..n-shift] to digits[shift..]
            for j in (shift..n).rev() {
                *p_out.add(j) = *p_out.add(j - shift);
            }
            for j in (0..shift).rev() {
                x = carry as f64 + 0.5;
                carry = super::fp_to_i32(d1_radix * x);
                *p_out.add(j) = super::fp_to_i16(x - dradix * carry as f64);
            }
        }
    }
}

/// Divide unsigned digit array by a scalar.
/// Uses raw pointers — callers guarantee valid pointers for n elements.
fn unsgn_idiv(
    n: usize,
    dradix: f64,
    exp1: i32,
    p_in: *const DgtInt,
    din2: f64,
    out_exp: &mut i32,
    p_out: *mut DgtInt,
) {
    let d1_in2 = 1f64 / din2;
    let mut shift = 0;
    let mut x = 0f64;

    unsafe {
        loop {
            x *= dradix;
            if shift <= n {
                x += *p_in.add(shift) as i32 as f64;
            }
            shift += 1;
            if x >= (din2 - 0.5) {
                break;
            }
        }
        x += 0.5;
        let mut ix = super::fp_to_i32(d1_in2 * x);
        let mut carry = super::fp_to_i32(x - din2 * ix as f64);
        *p_out.add(0) = ix as DgtInt;
        shift -= 1;
        *out_exp = exp1 - (shift as i32);
        if shift >= n {
            shift = n - 1;
        }
        for j in 1..(n - shift) {
            x = *p_in.add(j + shift) as i32 as f64 + dradix * carry as f64 + 0.5;
            ix = super::fp_to_i32(d1_in2 * x);
            carry = super::fp_to_i32(x - din2 * ix as f64);
            *p_out.add(j) = ix as DgtInt;
        }
        for j in (n - shift)..n {
            x = dradix * carry as f64 + 0.5;
            ix = super::fp_to_i32(d1_in2 * x);
            carry = super::fp_to_i32(x - din2 * ix as f64);
            *p_out.add(j) = ix as DgtInt;
        }
    }
}
