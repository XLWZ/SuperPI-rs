//! This file is a Rust translation (port) of the original C code.
//! 
//! Original Copyright (C) 1999 Takuya OOURA (http://momonga.t.u-tokyo.ac.jp/~ooura/fft.html)
//! Modifications Copyright (C) 2004, 2006 Dara Hazeghi (http://www.myownlittleworld.com/...)
//! 
//! Rust port and additional modifications Copyright (C) 2026 W.Z
//! 
//! This program is free software: you can redistribute it and/or modify
//! it under the terms of the MIT License
//! (or at your option) any later version, in accordance with the original 
//! license of the original package which permits use, copy, modification 
//! for any purpose without fee.
//! 
//! The above copyright notices and this permission notice shall be included 
//! in all copies or substantial portions of the Software.

pub mod dgtint_buffer;

pub type DgtInt = i16;
pub const DGT_INT_MAX: i32 = DgtInt::MAX as i32;

pub use dgtint_buffer::mul_radix_test;