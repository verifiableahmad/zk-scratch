use field::{Field, Goldilocks};
use std::ops::{Mul, Neg, Sub};
use std::ptr::addr_of;

#[derive(Debug, PartialEq)]
struct DivResult<F: Field> {
    quotient: Polynomial<F>,
    remainder: Polynomial<F>,
}

#[derive(Debug, PartialEq)]
struct SyntheticDivResult<F: Field> {
    poly: Polynomial<F>,
    remainder: F,
}

#[derive(Clone, Debug, PartialEq)]
struct Polynomial<F: Field> {
    coefficients: Vec<F>,
}

impl<F: Field> Polynomial<F> {
    fn new(mut coefficients: Vec<F>) -> Self {
        // Ignore trailing zeros
        let end = coefficients
            .iter()
            .rposition(|&c| c != F::ZERO)
            .map_or(0, |i| i + 1);
        coefficients.drain(end..);
        Self { coefficients }
    }
    fn degree(&self) -> Option<usize> {
        self.coefficients.len().checked_sub(1)
    }
    fn coefficient(&self, i: usize) -> Option<&F> {
        self.coefficients.get(i)
    }

    // Another impl is:
    // 1. store the last element (highest degree) in an accumulator
    // 2. highest degree coefficient gets multiplied by x
    // 3. next coefficient gets added to the value in the accumulator
    // 4. repeat until list of coefficients is complete
    // eg:
    //      x=5
    //      5x^3 + 2x^2 + 3x + 7 = 5*125 + 2*25 + 22 = 625 + 50 + 22 = 697
    //      [7,3,2,5]
    //      1. acc is 5 - we enter the loop
    //      2. i=2, acc is 5 * x (25) + 2 (from 2*x^2) = 27
    //      3. i=1, acc is 27 * x (135) + 3 (from 3*x) = 138
    //      4. i=0, acc is 138 * x (690) + 7 (constant) = 697
    fn eval(&self, x: F) -> F {
        let mut acc = F::ZERO;
        for i in (0..self.coefficients.len()).rev() {
            acc = acc.mul(x).add(self.coefficients[i]);
        }
        acc
    }

    // The goal of this algo is to get rid of the remainder's top term every iteration.
    // The comments run thru 2 iterations for x^3+2x^2+3x+4 divided by x+1 (from the tests)
    fn div(&self, g: Polynomial<F>) -> DivResult<F> {
        if self.coefficients.len() == 0 || g.degree() > self.degree() {
            DivResult {
                quotient: Polynomial::new(vec![]),
                remainder: self.clone(),
            }
        } else {
            let mut quotient = Polynomial {
                coefficients: vec![Field::ZERO; self.coefficients.len()],
            };
            let mut remainder_degree = self.degree().unwrap();
            let mut remainder = self.clone();
            let g_degree = g.degree().unwrap();

            while remainder_degree >= g_degree {
                // 1, 1
                let lead_r = remainder.coefficients.get(remainder_degree).unwrap();
                // 1, 1
                let lead_g = g.coefficients.get(g_degree);
                // 1, 1
                let div_result = lead_r.mul(lead_g.unwrap().inverse().unwrap());
                // 2, 1
                let deg_diff = remainder_degree.sub(g_degree);
                // div_result * X^deg_diff
                // [2] = 1, [1] = 1
                quotient.coefficients[deg_diff] = div_result;
                let mut temp_quotient = Polynomial {
                    coefficients: vec![Field::ZERO; quotient.coefficients.len()],
                };
                for i in 0..g.coefficients.len() {
                    // [2] = 1 * 1 = 1, [1] = 1 * 1 = 1
                    // [3] = 1 * 1 = 1, [2] = 1 * 1 = 1
                    temp_quotient.coefficients[i + deg_diff] = div_result.mul(g.coefficients[i]);
                }
                for i in 0..remainder.coefficients.len() {
                    // [0] = 4 - 0 = 4, [0] = 4 - 0 = 4
                    // [1] = 3 - 0 = 3, [1] = 3 - 1 = 2
                    // [2] = 2 - 1 = 1, [2] = 1 - 1 = 0
                    // [3] = 1 - 1 = 0
                    remainder.coefficients[i] =
                        remainder.coefficients[i].sub(temp_quotient.coefficients[i]);
                }

                // remainder = [4, 3, 1, 0], [4, 2, 0]
                // g = [1, 1], [1, 1]
                remainder = Polynomial::new(remainder.coefficients);
                if remainder.degree() == None {
                    break;
                }
                remainder_degree = remainder.degree().unwrap();
            }
            DivResult {
                quotient: Polynomial::new(quotient.coefficients),
                remainder,
            }
        }
    }

    fn add(self, g: Polynomial<F>) -> Polynomial<F> {
        let lhs_degree = match self.degree() {
            Some(v) => v,
            None => return g,
        };

        let rhs_degree = match g.degree() {
            Some(v) => v,
            None => return self,
        };

        let (shorter, longer) = if rhs_degree < lhs_degree {
            (&g, &self)
        } else {
            (&self, &g)
        };

        let mut result: Polynomial<F> = Polynomial {
            coefficients: vec![F::ZERO; longer.coefficients.len()],
        };

        for i in 0..longer.coefficients.len() {
            if i < shorter.coefficients.len() {
                result.coefficients[i] = shorter.coefficients[i] + longer.coefficients[i];
            } else {
                result.coefficients[i] = longer.coefficients[i];
            }
        }

        Polynomial::new(result.coefficients)
    }

    fn neg(mut self) -> Self {
        for c in self.coefficients.iter_mut() {
            *c = c.neg()
        }

        self
    }

    fn sub(self, g: Polynomial<F>) -> Polynomial<F> {
        self.add(g.neg())
    }

    fn scalar_mul(&mut self, s: F) -> Self {
        for c in self.coefficients.iter_mut() {
            *c = c.mul(s);
        }

        Polynomial::new(self.coefficients.clone())
    }

    fn mul(self, g: Polynomial<F>) -> Polynomial<F> {
        let f_len = self.coefficients.len();
        let g_len = g.coefficients.len();

        let mut result = Polynomial {
            coefficients: vec![F::ZERO; f_len + g_len],
        };

        for i in 0..f_len {
            for j in 0..g_len {
                result.coefficients[i + j] += self.coefficients[i].mul(g.coefficients[j]);
            }
        }
        Polynomial::new(result.coefficients)
    }

    // Steps for Synthetic Division:
    //      1. take in a poly of the form x-a or x+a (monic: largest term coeff is 1)
    //      2. find what makes the poly result to zero by flipping the sign of the const_a
    //      3. start a loop:
    //      4. for every coefficient c, multiply by const_a and then add the product to the next c
    //      5. the accumulator value gets saved for the result polynomial
    //      6. the final multiplication result is the remainder
    // Example in comments shows the iterations for: x^2+5x+6 divided by x-2
    fn synthetic_div(&self, g: Polynomial<F>) -> SyntheticDivResult<F> {
        // For x-2 the root is 2, we flip -2 to become 2 so (2)-2=0
        let g_root = g.coefficients[0].neg();
        // Accumulator starts with largest degree coefficient
        // 1 in [6, 5, 1]
        let mut acc = self.coefficients[self.degree().unwrap()];
        // result = [1, 1]
        let mut result = Polynomial {
            coefficients: vec![acc; self.degree().unwrap()],
        };

        // Traverse in reverse order (2 iter only for the example)
        for i in (0..self.coefficients.len() - 1).rev() {
            // acc = 1 * 2 + 5 (coefficients[1]) = 7, acc = 7 * 2 + 6 = 20
            acc = acc.mul(g_root) + self.coefficients[i];
            // i = 1, i = 0
            if i > 0 {
                // result.coefficients[0] = 7
                result.coefficients[i - 1] = acc;
            }
        }

        // result.coefficients = [7, 1]
        // remainder = acc = 20
        SyntheticDivResult {
            poly: result,
            remainder: acc,
        }
    }

    fn interpolate(points: &Vec<(F, F)>) -> Polynomial<F> {
        let degree = points.len();
        let mut z_poly = Polynomial::new(vec![F::ONE]);
        let mut result = Polynomial::new(vec![F::ZERO]);

        // Build the global polynomial
        for (x, y) in points.iter() {
            // z_poly *= -x+1X
            z_poly = z_poly.mul(Polynomial::new(vec![(*x).neg(), F::ONE]));
            println!("{:?}", z_poly);
        }

        for i in 0..degree {
            let mut numerator =
                z_poly.synthetic_div(Polynomial::new(vec![points[i].0.neg(), F::ONE]));
            let denominator = numerator.poly.eval(points[i].0);
            let li = numerator.poly.scalar_mul(denominator.inverse().unwrap());
            result = result.add(li.mul(Polynomial::new(vec![points[i].1])));
        }

        result
    }

    fn barycentric_eval(z: F, evals: Vec<F>) -> F {
        /*
            a. this method takes 2 inputs:
                - z: an F point to evaluate at
                - evals: n trace values where every entry is f(omega^i)
            b. steps are as follows:
                1. compute z_n=z^n once (since n is a power of 2, we can use the squaring method)
                2. calculate omega = root_of_unity(log2(n: the evals param length))
                3. handle when z belongs to H. if z^n-1=0, that means z^n is 1, and it's one of the points omega^i
                   which means the formula would divide by zero. in that case, walk thru the powers of omega and
                   find the i where omega^i=z and return evals[i] as the result
                4. create omega_powered variable as 1 to maintain the different omega^i values
                5. set an accumulator (acc=0) and start a loop from 0 to n-1:
                    5.1 diff = z-omega^i (diff between the point we want to evaluate and every element in H, the subgroup)
                    5.2 acc += evals[i] * omega^i * diff.inverse()
                    5.3 advance omega^i to omega^(i+1): omega_powered *= omega
                6. f(z) = acc * (z_n - 1) * n.inverse() (this is the f(z), the y)
        */

        let n = evals.len();
        assert_ne!(n, 0, "n must not be zero");
        assert_eq!(n & (n - 1), 0, "n must be a power of two");

        let z_n = z.pow(n as u64);
        let omega = F::root_of_unity(n.ilog2());
        let mut omega_powered = F::ONE;

        if z_n == F::ONE {
            for i in 0..n as u64 {
                if omega_powered == z {
                    return evals[i as usize];
                }
                omega_powered *= omega
            }
            unreachable!()
        }

        let mut acc = F::ZERO;
        omega_powered = F::ONE;

        for i in 0..n {
            let diff_inverse = z.sub(omega_powered).inverse().unwrap();
            acc = acc + (evals[i] * omega_powered * diff_inverse);
            omega_powered *= omega;
        }

        acc * z_n
            .sub(F::ONE)
            .mul(F::from_u64(n as u64).inverse().unwrap())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field::Goldilocks;
    use std::ops::Neg;
    #[test]
    fn test_degree() {
        // 5x^3 + 2x^2 + 3x
        let degree: usize = 3;
        let coefficients: Vec<Goldilocks> = vec![
            Goldilocks::ZERO,
            Goldilocks(3),
            Goldilocks(2),
            Goldilocks(5),
            Goldilocks(0),
            Goldilocks(0),
        ];
        let poly = Polynomial::new(coefficients);
        assert_eq!(poly.degree().unwrap(), degree);
    }
    #[test]
    fn test_empty() {
        let empty_coefficients: Vec<Goldilocks> = vec![];
        let poly = Polynomial::new(empty_coefficients);
        assert_eq!(poly.degree(), None)
    }
    #[test]
    fn test_zeros_only() {
        let zero_coefficients: Vec<Goldilocks> = vec![Goldilocks::ZERO, Goldilocks::ZERO];
        let poly = Polynomial::new(zero_coefficients);
        assert_eq!(poly.degree(), None)
    }

    #[test]
    fn test_coefficient() {
        // 5x^3 + 2x^2 + 3x
        let coefficients: Vec<Goldilocks> = vec![
            Goldilocks::ZERO,
            Goldilocks(3),
            Goldilocks(2),
            Goldilocks(5),
            Goldilocks(0),
            Goldilocks(0),
        ];
        let poly = Polynomial::new(coefficients);
        assert_eq!(poly.coefficient(3).unwrap(), &Goldilocks(5));
    }
    #[test]
    fn test_out_of_range_coefficient() {
        // 5x^3 + 2x^2 + 3x
        let coefficients: Vec<Goldilocks> = vec![
            Goldilocks::ZERO,
            Goldilocks(3),
            Goldilocks(2),
            Goldilocks(5),
            Goldilocks(0),
            Goldilocks(0),
        ];
        let poly = Polynomial::new(coefficients);
        assert_eq!(poly.coefficient(5), None);
    }

    #[test]
    fn test_eval() {
        // x=5
        // 5x^3 + 2x^2 + 3x + 7 = 5*125 + 2*25 + 22 = 625 + 50 + 22 = 697
        let coefficients: Vec<Goldilocks> = vec![
            Goldilocks(7),
            Goldilocks(3),
            Goldilocks(2),
            Goldilocks(5),
            Goldilocks(0),
            Goldilocks(0),
        ];
        let poly = Polynomial::new(coefficients);
        assert_eq!(poly.eval(Goldilocks(5)), Goldilocks(697));
    }
    #[test]
    fn test_eval_at_zero() {
        let coefficients: Vec<Goldilocks> = vec![
            Goldilocks(7),
            Goldilocks(3),
            Goldilocks(2),
            Goldilocks(5),
            Goldilocks(0),
            Goldilocks(0),
        ];
        let poly = Polynomial::new(coefficients);
        assert_eq!(poly.eval(Goldilocks(0)), Goldilocks(7));
    }

    #[test]
    fn test_eval_zero_poly() {
        let coefficients: Vec<Goldilocks> = vec![Goldilocks(0), Goldilocks(0), Goldilocks(0)];
        let poly = Polynomial::new(coefficients);
        assert_eq!(poly.eval(Goldilocks(5)), Goldilocks::ZERO);
    }

    #[test]
    fn test_monic_divisor_nonzero_remainder() {
        // x^3+2x^2+3x+4
        let f_coeffs: Vec<Goldilocks> =
            vec![Goldilocks(4), Goldilocks(3), Goldilocks(2), Goldilocks(1)];
        // x+1
        let g_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(1)];
        let quotient_coeffs: Vec<Goldilocks> = vec![Goldilocks(2), Goldilocks(1), Goldilocks(1)];
        let remainder_coeffs: Vec<Goldilocks> = vec![Goldilocks(2)];

        let f = Polynomial::new(f_coeffs);
        let g = Polynomial::new(g_coeffs);
        let q = Polynomial::new(quotient_coeffs);
        let r = Polynomial::new(remainder_coeffs);

        assert_eq!(
            f.div(g),
            DivResult {
                quotient: q,
                remainder: r
            }
        );
    }

    #[test]
    fn test_add() {
        let f_coeffs: Vec<Goldilocks> =
            vec![Goldilocks(4), Goldilocks(3), Goldilocks(2), Goldilocks(1)];
        let g_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(1)];

        let f = Polynomial::new(f_coeffs);
        let g = Polynomial::new(g_coeffs);

        let result: Vec<Goldilocks> =
            vec![Goldilocks(5), Goldilocks(4), Goldilocks(2), Goldilocks(1)];
        let r = Polynomial::new(result);

        assert_eq!(f.add(g), r);
    }

    #[test]
    fn test_add_zero_poly() {
        let f_coeffs: Vec<Goldilocks> =
            vec![Goldilocks(4), Goldilocks(3), Goldilocks(2), Goldilocks(1)];
        let f = Polynomial::new(f_coeffs);
        let result = f.clone();
        let zero_poly: Polynomial<Goldilocks> = Polynomial::new(vec![Field::ZERO]);

        assert_eq!(f.add(zero_poly), result);
    }

    #[test]
    fn test_add_to_zero_poly() {
        let f_coeffs: Vec<Goldilocks> =
            vec![Goldilocks(4), Goldilocks(3), Goldilocks(2), Goldilocks(1)];
        let f = Polynomial::new(f_coeffs);
        let result = f.clone();
        let zero_poly: Polynomial<Goldilocks> = Polynomial::new(vec![Field::ZERO]);

        assert_eq!(zero_poly.add(f), result);
    }

    #[test]
    fn test_cancellation() {
        let f_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(0), Goldilocks(1)];
        let g_coeffs: Vec<Goldilocks> = vec![Goldilocks(0), Goldilocks(0), Goldilocks::ONE.neg()];

        let one_poly = Polynomial::new(vec![Goldilocks::ONE]);

        let f = Polynomial::new(f_coeffs);
        let g = Polynomial::new(g_coeffs);

        assert_eq!(f.add(g), one_poly);
    }

    #[test]
    fn test_complete_cancellation() {
        let f_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(0), Goldilocks(1)];
        let empty_poly = Polynomial::new(vec![]);

        let f = Polynomial::new(f_coeffs);
        let f_clone = f.clone();

        assert_eq!(f.add(f_clone.neg()), empty_poly);
    }

    #[test]
    fn test_subtraction() {
        let f_coeffs: Vec<Goldilocks> =
            vec![Goldilocks(4), Goldilocks(3), Goldilocks(2), Goldilocks(1)];
        let g_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(1)];

        let f = Polynomial::new(f_coeffs);
        let g = Polynomial::new(g_coeffs);

        let result: Vec<Goldilocks> =
            vec![Goldilocks(3), Goldilocks(2), Goldilocks(2), Goldilocks(1)];
        let r = Polynomial::new(result);

        assert_eq!(f.sub(g), r);
    }

    #[test]
    fn test_poly_minus_itself() {
        let f_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(0), Goldilocks(1)];
        let empty_poly = Polynomial::new(vec![]);
        let f = Polynomial::new(f_coeffs);
        let f_clone = f.clone();
        assert_eq!(f.sub(f_clone), empty_poly);
    }

    #[test]
    fn test_poly_minus_zero() {
        let f_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(0), Goldilocks(1)];
        let f = Polynomial::new(f_coeffs);
        let empty_poly = Polynomial::new(vec![]);
        assert_eq!(f.clone().sub(empty_poly), f);
    }

    #[test]
    fn test_zero_minus_poly() {
        let f_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(0), Goldilocks(1)];
        let f = Polynomial::new(f_coeffs);
        let empty_poly = Polynomial::new(vec![]);
        assert_eq!(empty_poly.sub(f.clone()), f.neg());
    }

    #[test]
    fn test_minus_then_add() {
        let f_coeffs: Vec<Goldilocks> = vec![Goldilocks(6), Goldilocks(1), Goldilocks(1)];
        let f = Polynomial::new(f_coeffs);
        let g = Polynomial::new(vec![Goldilocks(5)]);
        let result: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(1), Goldilocks(1)];
        let r = Polynomial::new(result);
        assert_eq!(f.clone().sub(g.clone()), r);
        assert_eq!(r.add(g), f);
    }

    #[test]
    fn test_synthetic_div() {
        // 3x^3-5x^2+x-2
        let f_coeffs: Vec<Goldilocks> = vec![
            Goldilocks(2).neg(),
            Goldilocks(1),
            Goldilocks(5).neg(),
            Goldilocks(3),
        ];
        let f = Polynomial::new(f_coeffs);
        // x-2
        let g_coeffs: Vec<Goldilocks> = vec![Goldilocks(2).neg(), Goldilocks(1)];
        let g = Polynomial::new(g_coeffs);
        let expected_coeffs: Vec<Goldilocks> = vec![Goldilocks(3), Goldilocks(1), Goldilocks(3)];
        let expected_remainder = Goldilocks(4);
        let result: SyntheticDivResult<Goldilocks> = f.synthetic_div(g);
        assert_eq!(result.poly.coefficients, expected_coeffs);
        assert_eq!(result.remainder, expected_remainder);
    }

    #[test]
    fn test_interpolation() {
        let points: Vec<(Goldilocks, Goldilocks)> = vec![
            (Goldilocks(0), Goldilocks(1)),
            (Goldilocks(1), Goldilocks(3)),
            (Goldilocks(2), Goldilocks(7)),
        ];
        let expected_coeffs: Vec<Goldilocks> = vec![Goldilocks(1), Goldilocks(1), Goldilocks(1)];
        let result: Polynomial<Goldilocks> = Polynomial::<Goldilocks>::interpolate(&points);
        assert_eq!(result.coefficients, expected_coeffs);
    }

    #[test]
    fn test_barycentric_eval() {
        let points_length_log2: u32 = 2; // size is 4
        let omega = Goldilocks::root_of_unity(points_length_log2);
        let omega_pow2 = omega * omega;
        let omega_pow3 = omega_pow2 * omega;
        let omega_pow4 = omega_pow3 * omega;
        let omega_pow5 = omega_pow4 * omega;
        // Order matters here. Omega^4 is the smallest
        let points: Vec<(Goldilocks, Goldilocks)> = vec![
            (omega_pow4, Goldilocks(3)),
            (omega_pow5, Goldilocks(1)),
            (omega_pow2, Goldilocks(2)),
            (omega_pow3, Goldilocks(3)),
        ];
        let z = Goldilocks(5);
        let interpolated: Polynomial<Goldilocks> = Polynomial::<Goldilocks>::interpolate(&points);
        // Barycentric evals take the y points
        let evals = vec![points[0].1, points[1].1, points[2].1, points[3].1];
        let barycentric_eval: Goldilocks = Polynomial::<Goldilocks>::barycentric_eval(z, evals);
        assert_eq!(interpolated.eval(z), barycentric_eval);
    }

    #[test]
    fn test_div_by_vanishing_poly() {
        let a_points: Vec<(Goldilocks, Goldilocks)> = vec![
            (Goldilocks(1), Goldilocks(2)),
            (Goldilocks(2), Goldilocks(4)),
        ];
        let b_points: Vec<(Goldilocks, Goldilocks)> = vec![
            (Goldilocks(1), Goldilocks(3)),
            (Goldilocks(2), Goldilocks(5)),
        ];
        let o_points: Vec<(Goldilocks, Goldilocks)> = vec![
            (Goldilocks(1), Goldilocks(6)),
            (Goldilocks(2), Goldilocks(20)),
        ];

        let a_interpolated: Polynomial<Goldilocks> =
            Polynomial::<Goldilocks>::interpolate(&a_points);
        let b_interpolated: Polynomial<Goldilocks> =
            Polynomial::<Goldilocks>::interpolate(&b_points);
        let o_interpolated: Polynomial<Goldilocks> =
            Polynomial::<Goldilocks>::interpolate(&o_points);

        let z_h: Polynomial<Goldilocks> =
            Polynomial::<Goldilocks>::new(vec![Goldilocks(2), Goldilocks(3).neg(), Goldilocks(1)]);

        let c = a_interpolated.mul(b_interpolated).sub(o_interpolated);
        let result = c.div(z_h);

        assert_eq!(result.quotient.coefficients[0], Goldilocks(4));
        assert_eq!(result.remainder.coefficients, vec![]);
    }

    #[test]
    fn test_vanishing_poly_on_subgroup_and_coset() {
        let points_length_log2: u32 = 2; // size of H is 4
        // 281474976710656
        let omega = Goldilocks::root_of_unity(points_length_log2);
        let omega_pow2 = omega * omega;
        let omega_pow3 = omega_pow2 * omega;
        // this is 1 since it's omega^4
        let omega_pow4 = omega_pow3 * omega;

        // subgroup H
        let sg_points = vec![
            omega_pow4,
            omega,
            omega_pow2,
            omega_pow3,
        ];

        // gH coset points
        let coset_points = vec![
            omega_pow4.mul(Goldilocks(Goldilocks::GENERATOR)),
            omega.mul(Goldilocks(Goldilocks::GENERATOR)),
            omega_pow2.mul(Goldilocks(Goldilocks::GENERATOR)),
            omega_pow3.mul(Goldilocks(Goldilocks::GENERATOR)),
        ];

        // Vanishing polynomial: X^4-1
        let z_h = Polynomial::new(vec![
            Goldilocks(1).neg(),
            Goldilocks::ZERO,
            Goldilocks::ZERO,
            Goldilocks::ZERO,
            Goldilocks(1),
        ]);

        let mut cp_result: Vec<Goldilocks> = vec![];
        for cp in coset_points.iter() {
            cp_result.push(z_h.eval(*cp));
        }

        assert_eq!(
            coset_points,
            vec![
                Goldilocks(7),
                Goldilocks(1970324836974592),
                Goldilocks(18446744069414584314),
                Goldilocks(18444773744577609729),
            ]
        );

        assert_eq!(
            cp_result,
            vec![
                Goldilocks(2400),
                Goldilocks(2400),
                Goldilocks(2400),
                Goldilocks(2400),
            ]
        );

        let mut sg_result: Vec<Goldilocks> = vec![];
        for sgp in sg_points.iter() {
            sg_result.push(z_h.eval(*sgp));
        }

        assert_eq!(
            sg_result,
            vec![
                Goldilocks::ZERO,
                Goldilocks::ZERO,
                Goldilocks::ZERO,
                Goldilocks::ZERO,
            ]
        );
    }
}
