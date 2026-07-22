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

impl DgtIntBuffer {
    pub fn load_0(&mut self, n: usize, _radix: i32) {
        self.sign = 0;
        self.exp = 0;
        self.digits[..n].fill(0);
    }

    pub fn load_1(&mut self, n: usize, _radix: i32) {
        self.sign = 1;
        self.exp = 0;
        self.digits[0] = 1;
        self.digits[1..n].fill(0);
    }

    pub fn round(&mut self, n: usize, radix: i32, m: usize) {
        if m < n {
            let mut x = 2 * self.digits[m] as i32;
            self.digits[m..n].fill(0);
            if x >= radix {
                for digit in self.digits[..m].iter_mut().rev() {
                    x = *digit as i32 + 1;
                    if x < radix {
                        *digit = x as DgtInt;
                        break;
                    }
                    *digit = 0;
                }
                if x >= radix {
                    self.digits[0] = 1;
                    self.exp += 1;
                }
            }
        }
    }
}
