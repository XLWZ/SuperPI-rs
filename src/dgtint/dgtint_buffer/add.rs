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
                        self.digits.as_ptr(),
                        in2.exp,
                        in2.digits.as_ptr(),
                    )
            }
        }
    }

    pub fn add(&mut self, n: usize, radix: i32, in1: Option<&Self>, in2: Option<&Self>) {
        let sgn1 = in1.map_or(self.sign, |r| r.sign);
        let exp1 = in1.map_or(self.exp, |r| r.exp);
        let sgn2 = in2.map_or(self.sign, |r| r.sign);
        let exp2 = in2.map_or(self.exp, |r| r.exp);

        // Resolve Option<&Self> to raw pointers ONCE at function entry.
        // When None, the input aliases with self — raw pointers handle this safely
        // because the algorithms process digits in reverse order.
        let p1 = in1.map_or(self.digits.as_ptr(), |r| r.digits.as_ptr());
        let p2 = in2.map_or(self.digits.as_ptr(), |r| r.digits.as_ptr());
        let po = self.digits.as_mut_ptr();

        let mut expdif = exp1 - exp2;
        let mut outexp = if expdif < 0 { exp2 } else { exp1 };
        let mut outsgn = sgn1 * sgn2;

        if outsgn >= 0 {
            outsgn = if outsgn > 0 {
                sgn1
            } else {
                outexp = exp1 + exp2;
                expdif = 0;
                sgn1 + sgn2
            };
            outexp += if expdif >= 0 {
                unexp_add(n, radix, expdif as usize, p1, p2, po)
            } else {
                unexp_add(n, radix, (-expdif) as usize, p2, p1, po)
            };
        } else {
            outsgn = unsgn_cmp(n, exp1, p1, exp2, p2);
            expdif = if outsgn >= 0 {
                unexp_sub(n, radix, expdif as usize, p1, p2, po) as i32
            } else {
                unexp_sub(n, radix, (-expdif) as usize, p2, p1, po) as i32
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
        let sgn1 = in1.map_or(self.sign, |r| r.sign);
        let exp1 = in1.map_or(self.exp, |r| r.exp);
        let sgn2 = in2.map_or(self.sign, |r| r.sign);
        let exp2 = in2.map_or(self.exp, |r| r.exp);

        let p1 = in1.map_or(self.digits.as_ptr(), |r| r.digits.as_ptr());
        let p2 = in2.map_or(self.digits.as_ptr(), |r| r.digits.as_ptr());
        let po = self.digits.as_mut_ptr();

        let mut expdif = exp1 - exp2;
        let mut outexp = if expdif < 0 { exp2 } else { exp1 };
        let mut outsgn = sgn1 * sgn2;

        if outsgn <= 0 {
            outsgn = if outsgn < 0 {
                sgn1
            } else {
                outexp = exp1 + exp2;
                expdif = 0;
                sgn1 - sgn2
            };
            outexp += if expdif >= 0 {
                unexp_add(n, radix, expdif as usize, p1, p2, po)
            } else {
                unexp_add(n, radix, (-expdif) as usize, p2, p1, po)
            }
        } else {
            outsgn = unsgn_cmp(n, exp1, p1, exp2, p2);
            expdif = if outsgn >= 0 {
                unexp_sub(n, radix, expdif as usize, p1, p2, po) as i32
            } else {
                unexp_sub(n, radix, (-expdif) as usize, p2, p1, po) as i32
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

/// Compare absolute values. Returns 1, -1, or 0.
/// Uses raw pointers — callers must ensure pointers are valid for `n` elements.
fn unsgn_cmp(n: usize, exp1: i32, p1: *const DgtInt, exp2: i32, p2: *const DgtInt) -> i8 {
    match exp1.cmp(&exp2) {
        Ordering::Greater => 1,
        Ordering::Less => -1,
        Ordering::Equal => {
            for i in 0..n {
                // Safety: callers guarantee p1/p2 point to buffers of at least n elements.
                let d1 = unsafe { *p1.add(i) } as i32;
                let d2 = unsafe { *p2.add(i) } as i32;
                match d1.cmp(&d2) {
                    Ordering::Greater => return 1,
                    Ordering::Less => return -1,
                    Ordering::Equal => continue,
                }
            }
            0
        }
    }
}

/// Add two unsigned digit arrays. Follows the C implementation's branch-free
/// carry convention: carry ∈ {0, -1}, digit = x - (radix & carry).
/// Returns the final carry (0 or -1), which the caller negates for exponent adjustment.
fn unexp_add(
    n: usize,
    radix: i32,
    expdif: usize,
    in1: *const DgtInt,
    in2: *const DgtInt,
    out: *mut DgtInt,
) -> i32 {
    let expdif = expdif.min(n);
    // carry is 0 or -1 (matching C: carry = x >= radix ? -1 : 0)
    let mut carry: i32 = 0;

    // Safety: callers guarantee in1/in2/out point to valid buffers of n elements.
    // The algorithm processes digits from high to low, so in-place aliasing is safe.
    unsafe {
        if expdif == 0 && *in1.add(0) as i32 + *in2.add(0) as i32 >= radix {
            let mut x = *in1.add(n - 1) as i32 + *in2.add(n - 1) as i32;
            carry = if x >= radix { -1 } else { 0 };
            for j in (1..n).rev() {
                x = *in1.add(j - 1) as i32 + *in2.add(j - 1) as i32 - carry;
                carry = if x >= radix { -1 } else { 0 };
                *out.add(j) = (x - (radix & carry)) as DgtInt;
            }
            *out.add(0) = (-carry) as DgtInt;
        } else {
            for j in (expdif..n).rev() {
                let x = *in1.add(j) as i32 + *in2.add(j - expdif) as i32 - carry;
                carry = if x >= radix { -1 } else { 0 };
                *out.add(j) = (x - (radix & carry)) as DgtInt;
            }
            for j in (0..expdif).rev() {
                let x = *in1.add(j) as i32 - carry;
                carry = if x >= radix { -1 } else { 0 };
                *out.add(j) = (x - (radix & carry)) as DgtInt;
            }
            if carry != 0 {
                // shift digits right by 1 (manual memmove)
                for j in (1..n).rev() {
                    *out.add(j) = *out.add(j - 1);
                }
                *out.add(0) = (-carry) as DgtInt;
            }
        }
    }
    -carry
}

/// Subtract two unsigned digit arrays (in1 - in2).
/// Uses the C convention: borrow ∈ {0, -1}, digit = x + (radix & borrow).
/// Returns the number of cancelled leading zeros.
fn unexp_sub(
    n: usize,
    radix: i32,
    expdif: usize,
    in1: *const DgtInt,
    in2: *const DgtInt,
    out: *mut DgtInt,
) -> usize {
    let expdif = expdif.min(n);
    // borrow is 0 or -1 (matching C: borrow = x < 0 ? -1 : 0)
    let mut borrow: i32 = 0;

    // Safety: callers guarantee valid pointers for n elements.
    // Reverse iteration makes in-place aliasing safe.
    unsafe {
        for j in (expdif..n).rev() {
            let x = *in1.add(j) as i32 - *in2.add(j - expdif) as i32 + borrow;
            borrow = if x < 0 { -1 } else { 0 };
            *out.add(j) = (x + (radix & borrow)) as DgtInt;
        }
        for j in (0..expdif).rev() {
            let x = *in1.add(j) as i32 + borrow;
            borrow = if x < 0 { -1 } else { 0 };
            *out.add(j) = (x + (radix & borrow)) as DgtInt;
        }

        // Count and remove leading zeros (ncancel)
        let mut ncancel = 0;
        for j in 0..n {
            if *out.add(j) != 0 {
                break;
            }
            ncancel = j + 1;
        }
        if ncancel > 0 && ncancel < n {
            for j in 0..(n - ncancel) {
                *out.add(j) = *out.add(j + ncancel);
            }
            for j in (n - ncancel)..n {
                *out.add(j) = 0;
            }
        }
        ncancel
    }
}
