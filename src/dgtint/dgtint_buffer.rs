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

mod load;
mod add;
mod imul;
mod mul;
mod inv;
mod io;

pub struct DgtIntBuffer {
    sign: i8,
    exp: i32,
    digits: Box<[DgtInt]>,
}

impl DgtIntBuffer {
    pub fn new(size: usize) -> Self {
        Self {
            sign: 0,
            exp: 0,
            digits: vec![0 as DgtInt; size].into_boxed_slice(),
        }
    }

    pub fn sign(&self) -> i8 {
        self.sign
    }

    pub fn exp(&self) -> i32 {
        self.exp
    }
}

/// Truncating `f64 -> i32` conversion, mirroring the C original's plain
/// `(int)` casts. The value must be finite and in `[-(2^31), 2^31)`; the
/// digit algorithms guarantee this by construction, and debug builds assert
/// it so any future violation is caught immediately.
#[inline]
pub(crate) fn fp_to_i32(x: f64) -> i32 {
    debug_assert!(x.is_finite(), "fp_to_i32: non-finite value {x}");
    debug_assert!(
        x >= -2147483648.0 && x < 2147483648.0,
        "fp_to_i32: value {x} out of i32 range"
    );
    unsafe { x.to_int_unchecked() }
}

/// Truncating `f64 -> i16` conversion, mirroring the C original's plain
/// `(DGTINT)` casts. Values are always digits in `[0, radix)` with
/// `radix <= 10000`, so this is in range by construction; debug builds assert
/// it anyway.
#[inline]
pub(crate) fn fp_to_i16(x: f64) -> i16 {
    debug_assert!(x.is_finite(), "fp_to_i16: non-finite value {x}");
    debug_assert!(
        x >= -32768.0 && x < 32768.0,
        "fp_to_i16: value {x} out of i16 range"
    );
    unsafe { x.to_int_unchecked() }
}

pub use mul::mul_radix_test;
