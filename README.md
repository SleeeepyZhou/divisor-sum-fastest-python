# Divisor sum for 128 big numbers

Computes sigma(X), the sum of every positive divisor of X, for up to 128
integers X below 2^62, in Python 3.13 with the standard library only.

X is factored with trial division by the small primes, a deterministic
Miller-Rabin test (the seven bases that decide every n < 2^64) and
Pollard's rho with Brent's cycle search; sigma is then the product of
(p^(e+1) - 1) / (p - 1) over the prime powers p^e. The exact sum is kept as
a Python integer, so it never wraps.

## Usage

The grader runs `python3 -P -s main.py`. The program reads the only file in
`/input` (or `$MAKEFUN_INPUT_DIR`) and writes the answers to
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`), one sigma per line in the
input's order.

## License

MIT
