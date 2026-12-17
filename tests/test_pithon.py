import sys, atexit; sys.dont_write_bytecode = True; atexit.register(lambda: sys.stdin.isatty() and input("Press enter to close..."))
import math
from itertools import islice
from pithon import pi

def assert_raises(exc_type, fn, *args, **kwargs):
    try:
        fn(*args, **kwargs)
    except exc_type:
        return
    raise AssertionError(f"Expected {exc_type.__name__} to be raised.")

print("Running pithon test suite...")

# 1. Identity, representation, formatting & float compatibility
assert repr(pi) == 'π'
assert str(pi) == 'π'
assert f"{pi}" == 'π'
assert isinstance(pi, float)
assert f"{pi:.50f}" == "3.14159265358979323846264338327950288419716939937511"
assert f"{pi:.80f}".endswith("058209749445923078164062862090")  # Rounded at 80th place (81st digit is 9)
assert pi.decimal(80).endswith("058209749445923078164062862089")  # Exact unrounded 80th digit

# 2. Indexing, slicing, and error bounds
assert pi[0] == '3'
assert pi[1] == '1'
assert pi[2] == '4'
assert pi[:10] == "3141592653"
assert pi[1:6] == "14159"
assert pi[10:0:-2] == "52941"  # Negative step on valid positive bounds
assert_raises(IndexError, lambda: pi[-1])
assert_raises(IndexError, lambda: pi[-5:5])
assert_raises(IndexError, lambda: pi[0:-1])
assert_raises(ValueError, lambda: pi[:])
assert_raises(ValueError, lambda: pi[5:])
assert_raises(TypeError, lambda: pi["0"])

# 3. Decimal formatting & SymPy-style evalf
assert pi.decimal(0) == "3"
assert pi.decimal(5) == "3.14159"
assert_raises(ValueError, pi.decimal, -1)
assert str(pi.evalf(30)) == "3.14159265358979323846264338327950289"
assert_raises(ValueError, pi.evalf, 0)

# 4. MPFR arithmetic, chaining & high-precision comparisons
pi.set_precision(256)
assert pi != math.pi
assert not (pi == math.pi)
assert pi > math.pi
assert pi >= math.pi
assert math.pi < pi
assert math.pi <= pi
assert pi == pi

pi.set_precision(dps=100)
assert str(pi * 2).startswith("6.2831853071795864769252867665590057683943387987502116419498891846156328125724179972560696506842341359")
assert str((pi * 2) + 1).startswith("7.2831853071795864769252867665590057683943387987502116419498891846156328125724179972560696506842341359")
assert_raises(ValueError, pi.set_precision)
assert_raises(ValueError, lambda: pi.set_precision(256, dps=100))
pi.set_precision(256)

# 5. Exact trigonometry
assert abs(float(pi.sin())) < 1e-75
assert abs(float(pi.cos()) + 1.0) < 1e-75
assert abs(float(pi.tan())) < 1e-75

# 6. Subsequence search & 'in' operator
assert '999999' in pi
assert 999999 in pi
assert pi.find('999999') == 762
assert pi.find("3.14159") == 0
assert pi.find("123456789", max_digits=5_000) == -1
assert "123456789" not in pi  # Not present in first 1,000,000 digits
assert_raises(ValueError, pi.find, "3.14abc")

# 7. BBP hex jump & arbitrary bases
assert ''.join(pi.hex_at(i) for i in range(8)) == "243f6a88"
assert pi.hex_at(10_000) == "8"
assert_raises(IndexError, pi.hex_at, -1)
assert pi.base(16, 16) == "3.243f6a8885a308d3"
assert pi.base(2, 16) == "11.0010010000111111"
assert pi.base(10, 0) == "3"
assert_raises(ValueError, pi.base, 1)
assert_raises(ValueError, pi.base, 37)

# 8. Continued fractions & convergents
assert pi.cf(6) == [3, 7, 15, 1, 292, 1]
assert pi.convergents(4) == [(3, 1), (22, 7), (333, 106), (355, 113)]

# 9. Digit stats & infinite lazy streaming
s = pi.stats(10_000)
assert sum(s.values()) == 10_000
assert s['0'] == 968 and s['9'] == 1014
assert_raises(ValueError, pi.stats, 0)
assert ''.join(islice(pi, 15)) == "314159265358979"

# 10. Cache cleanup verification
pi.clear_cache()
assert pi.__cache__ == ""
assert pi[5] == '9'  # Automatically repopulates cache on demand

print("All assertions passed successfully!")