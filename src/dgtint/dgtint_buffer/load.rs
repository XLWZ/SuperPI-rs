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
