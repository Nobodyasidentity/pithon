from __future__ import annotations
import math, gmpy2
from collections import Counter
from typing import Iterator

gmpy2.get_context().precision = 256

class π(float):
    """Arbitrary-precision π constant with exact digit indexing, BBP hex jump, search, streaming, and MPFR math."""
    def __new__(cls, precision: int = 256) -> π:
        return super().__new__(cls, math.pi)

    def __init__(self, precision: int = 256) -> None:
        self.__cache__: str = ""
        self.set_precision(precision)

    def __repr__(self) -> str: return 'π'
    def __str__(self) -> str: return 'π'

    def set_precision(self, bits: int | None = None, *, dps: int | None = None) -> π:
        """Sets MPFR precision via binary `bits` or decimal places `dps`, returning self."""
        if (bits is None) == (dps is None): raise ValueError("Specify either `bits` or `dps`.")
        b = int(dps * 3.321928094887362) + 16 if dps is not None else bits
        self.__precision__ = b
        gmpy2.get_context().precision = b
        self.__mpfr__ = gmpy2.const_pi()
        return self

    def __ensure_digits__(self, n: int) -> None:
        if len(self.__cache__) >= n: return
        t = n + 10
        with gmpy2.local_context(gmpy2.context(precision=int(t * 3.321928094887362) + 64)):
            self.__cache__ = f"{gmpy2.const_pi():.{t}f}".replace('.', '')[:n]

    def __getitem__(self, k: int | slice) -> str:
        """0-indexed digits skipping the decimal point (pi[0] == '3')."""
        if isinstance(k, slice):
            if k.stop is None: raise ValueError("Slice requires an upper bound.")
            if k.stop < 0 or (k.start is not None and k.start < 0): raise IndexError("Negative index unsupported.")
            self.__ensure_digits__(max(k.stop, (k.start + 1) if k.start is not None else 0))
            return self.__cache__[k]
        if isinstance(k, int):
            if k < 0: raise IndexError("Negative index unsupported.")
            self.__ensure_digits__(k + 1)
            return self.__cache__[k]
        raise TypeError("Indices must be integers or slices.")

    def __iter__(self) -> Iterator[str]:
        """Lazily yields infinite digits of π starting with '3'."""
        i, step = 0, 1024
        while True:
            self.__ensure_digits__(i + step)
            yield from self.__cache__[i:i + step]
            i += step

    def find(self, seq: str | int, max_digits: int = 1_000_000) -> int:
        """Finds 0-based index of a digit sequence in π (-1 if not found within max_digits)."""
        s = str(seq).replace('.', '')
        if not s.isdigit(): raise ValueError("Search sequence must contain only digits.")
        step = 10_000
        while True:
            idx = self.__cache__.find(s)
            if idx != -1: return idx
            if len(self.__cache__) >= max_digits: return -1
            self.__ensure_digits__(min(len(self.__cache__) + step, max_digits))
            step *= 2

    def __contains__(self, seq: object) -> bool:
        """Checks if a digit sequence appears in the first 1,000,000 digits of π."""
        return isinstance(seq, (str, int)) and self.find(seq) != -1

    def decimal(self, places: int) -> str:
        """Returns '3.' followed by exact decimal places of π."""
        if places < 0: raise ValueError("Decimal places must be non-negative.")
        self.__ensure_digits__(places + 1)
        return f"3.{self.__cache__[1:places + 1]}" if places else "3"

    def evalf(self, dps: int = 50):
        """Returns an MPFR evaluation of π with `dps` decimal digits of precision (SymPy-style)."""
        if dps < 1: raise ValueError("Decimal precision must be >= 1.")
        with gmpy2.local_context(gmpy2.context(precision=int(dps * 3.321928094887362) + 16)):
            return gmpy2.const_pi()

    def stats(self, n: int = 10_000) -> dict[str, int]:
        """Returns sorted frequency counts of digits '0'-'9' across the first `n` digits of π."""
        if n < 1: raise ValueError("Digit count must be >= 1.")
        self.__ensure_digits__(n)
        c = Counter(self.__cache__[:n])
        return {str(d): c[str(d)] for d in range(10)}

    def __bbp_sum__(self, j: int, n: int) -> float:
        s = 0.0
        for k in range(n + 1):
            r = 8 * k + j
            s = (s + pow(16, n - k, r) / r) % 1.0
        t, k = 0.0, n + 1
        while True:
            term = pow(16.0, n - k) / (8 * k + j)
            if term < 1e-17: break
            t += term
            k += 1
        return (s + t) % 1.0

    def hex_at(self, n: int) -> str:
        """Jumps directly to the n-th fractional hex digit of π (0-indexed: hex_at(0) == '2') via BBP."""
        if n < 0: raise IndexError("Index must be non-negative.")
        x = (4 * self.__bbp_sum__(1, n) - 2 * self.__bbp_sum__(4, n) - self.__bbp_sum__(5, n) - self.__bbp_sum__(6, n)) % 1.0
        return hex(int(x * 16))[2:]

    def base(self, b: int = 16, digits: int = 32) -> str:
        """Returns π in bases 2 → 36 (e.g., hex '3.243f6a8885a308d3...')."""
        if not 2 <= b <= 36: raise ValueError("Base must be between 2 and 36.")
        t = digits + 8
        bits = int(t * math.log2(b)) + 64
        with gmpy2.local_context(gmpy2.context(precision=bits)):
            s, exp, _ = gmpy2.const_pi().digits(b)
            return f"{s[:exp]}.{s[exp:exp + digits]}" if digits else s[:exp]

    def cf(self, terms: int = 10) -> list[int]:
        """Returns the first `terms` simple continued fraction coefficients [3, 7, 15, ...]."""
        with gmpy2.local_context(gmpy2.context(precision=max(256, terms * 16))):
            x, res = gmpy2.const_pi(), []
            for _ in range(terms):
                a = int(gmpy2.floor(x))
                res.append(a)
                rem = x - a
                if rem == 0: break
                x = 1 / rem
            return res

    def convergents(self, terms: int = 6) -> list[tuple[int, int]]:
        """Returns rational approximations (numerator, denominator), e.g., (22, 7), (355, 113)."""
        p0, p1, q0, q1, out = 0, 1, 1, 0, []
        for a in self.cf(terms):
            p0, p1 = p1, a * p1 + p0
            q0, q1 = q1, a * q1 + q0
            out.append((p1, q1))
        return out

    def sin(self): return gmpy2.sin(self.__mpfr__)
    def cos(self): return gmpy2.cos(self.__mpfr__)
    def tan(self): return gmpy2.tan(self.__mpfr__)

    def clear_cache(self) -> None:
        """Frees the cached digit string from memory."""
        self.__cache__ = ""

    def __format__(self, spec: str) -> str:
        if not spec: return 'π'
        digits = int(''.join(c for c in spec.split('.')[-1] if c.isdigit()) or 0)
        if digits > 60:
            with gmpy2.local_context(gmpy2.context(precision=int(digits * 3.322) + 64)):
                return format(gmpy2.const_pi(), spec)
        return format(self.__mpfr__, spec)

    def __add__(self, o): return self.__mpfr__ + o
    def __radd__(self, o): return o + self.__mpfr__
    def __sub__(self, o): return self.__mpfr__ - o
    def __rsub__(self, o): return o - self.__mpfr__
    def __mul__(self, o): return self.__mpfr__ * o
    def __rmul__(self, o): return o * self.__mpfr__
    def __truediv__(self, o): return self.__mpfr__ / o
    def __rtruediv__(self, o): return o / self.__mpfr__
    def __floordiv__(self, o): return self.__mpfr__ // o
    def __rfloordiv__(self, o): return o // self.__mpfr__
    def __mod__(self, o): return self.__mpfr__ % o
    def __rmod__(self, o): return o % self.__mpfr__
    def __pow__(self, o): return self.__mpfr__ ** o
    def __rpow__(self, o): return o ** self.__mpfr__
    def __neg__(self): return -self.__mpfr__
    def __pos__(self): return +self.__mpfr__
    def __abs__(self): return abs(self.__mpfr__)
    def __eq__(self, o): return True if o is self else bool(self.__mpfr__ == o)
    def __ne__(self, o): return False if o is self else bool(self.__mpfr__ != o)
    def __lt__(self, o): return bool(self.__mpfr__ < o)
    def __le__(self, o): return bool(self.__mpfr__ <= o)
    def __gt__(self, o): return bool(self.__mpfr__ > o)
    def __ge__(self, o): return bool(self.__mpfr__ >= o)
    def __hash__(self): return super().__hash__()

pi = π()
__all__ = ['pi']