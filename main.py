#!/usr/bin/env python3
"""Factor up to 128 integers below 2^62 into primes, fast.

Pipeline per number: chunked-gcd trial division by the primes below
1000, deterministic Miller-Rabin for < 2^64, a perfect-square check,
Pollard p-1 stages gated by a primorial gcd, then
Pollard-Brent rho with batched gcd.  Results are cached so a
repeated input value is factored once.
"""
import os
import sys
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit:step] = b"\x00" * ((limit - 1 - start) // step + 1)
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(1000)

# Group the small primes into chunks whose product fits in 62 bits, so
# one C-level gcd per chunk replaces dozens of Python-level divisions.
_CHUNKS = []
for _p in _SMALL:
    if _CHUNKS and _CHUNKS[-1][0] * _p < (1 << 62):
        _prod, _members = _CHUNKS[-1]
        _CHUNKS[-1] = (_prod * _p, _members + [_p])
    else:
        _CHUNKS.append((_p, [_p]))

# Precomputed constants (hex literals; computing them at start-up would
# cost over a millisecond of the timed run):
#   _PRIMORIAL_10K = product of the primes below 10000, used as a cheap
#       gate: gcd(m, it) == 1 proves m has no prime factor below 10000.
#   _PM1_E500 = lcm(1..500) exponent for Pollard's p-1 stage 1;
#   _PM1_R2500 / _PM1_R5000 extend that exponent to lcm(1..2500) and
#       lcm(1..5000) by raising the previous result to the ratio.
_PRIMORIAL_10K = int(
    "1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f5a74c2"
    "44cbbd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b4353d3f9cd3f69d"
    "5039256a9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f67093fe0d07594b978"
    "c0a3feb900816da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777e2dd1999fda0e9963a42a435"
    "66e4e51988673942a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee773d30645958644cc509ba78c6f3ec"
    "c4214e6871728f26ba5f9815d57acac2ea80c90ddcb85a7623dcfb9de3f86f52a254fcc35bc590b60d7b7c042fc18d70"
    "6124b19e9ce36350140758df8781b499fa96fb415fa9bb07d3bb3f9f403bf615a9b872b25648d19cdea9fc929d9f4a56"
    "914496d5c8629c969b468e8ac6d196fcfe1286f8877afd579d6aa3a4f8cf056a8158753578a21a49a4af92df82023383"
    "1b6fe2b14e765c863c0de31f7f9343bc80c8c4a2f0b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8"
    "c81a90e26f8c02fd62e97cb6d6aee8368a0160cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29f"
    "d7f66c09518def64216d08aa9233495148ec6aa35d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870"
    "d0892f3307a1ebd0bf5203f1408327e7ac7ef60e9eafb6b06c4049f76028af618d0996c27d24bff070059ea2601751ef"
    "26219e6692754d23f8a2689bfc16b49ac73b5cdbc3a7e5b75f0b035b187541f960b0362196b2d4087b8d2dad1210b042"
    "abdc00c098274ef91e3061c78af54081c6d619515c68e0f1db37ecdaba44b6a8381014f7b9dd2215c907a2428e85fe55"
    "8f8a88a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e439e1e160e8138326d57608edae1d3625d80a4f66"
    "848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f96cf30343e46cd0e98f561d17981117223dd"
    "110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301415c650c53d7d897488d5364dfdae96a"
    "73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368da9bca70b27d1b94ede3971c4469"
    "50bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba954623ecdab08ddf5e9950544"
    "514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d54729393824355f2b44193ff173ebd181eba"
    "e4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887008a4d4b04890079044cb932dce5b079845f"
    "2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a72f29b8dd9d34b0c0cee332ac9115831264b59dbbd"
    "32a087df61f085f4cfad765341410e11d5bce76a4430a6a789facc1bfb46dc5412e1fad589c491e0ba4be2f295685af2"
    "afcd6d8d49f804aa8bb585dc3d34da2f9d5857134567438d0ab4e62f254c40eab21274931344e6d31c608a4060ef2b6d"
    "a6e0966ff163b5d26f1f69bea023ac2c1607879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e6"
    "88070c78178fdb719774d00287afb693ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5"
    "132fc10a42a75c799499c9590503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b7770"
    "53578f392b02d4f8bea970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958"
    "fff4e35df3590fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf"
    "571484d7e9c28c472c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480"
    "f07b430574813a8cab73d8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d2991f6b7"
    "db8c6029f07bb62728391310bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637a96c465c1d32"
    "951cf44349a794f66395ebcbc46ec40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7f4105abb2906342d3f"
    "bb7b3a68fa4d6db0ff83efac965af7720b7949c3eb52dd2654165f1430955a0f540dc7b79d3dc2112af74004a7a856ee"
    "3d854446f3a4d594ec22486745cd1fbc9f4e36827b491bd9452971d780dc37a8590f2efb03619f7df79497aeb8ef8d1d"
    "7af0f576758004d9aa573a5d6571a57097741d4e552c46dec2a4ef0660b7471957fc4da8a780ab3e401eeac9e79a4ef2"
    "f72098f16129affdd72db08e38af3a2ee0fcca56242b11d5cf8a76bc1b9ac4c518dde57fb8c53680e0099eb459196197"
    "104a4d2649ecf35166"
    , 16)
_PM1_E500 = int(
    "d474c2d4b7330cfeb00f3a1574d81ab823102ec91693c48d9845eb359c0da8609477df49598d1d838c8bb315a5add55b"
    "b193f4f790e6ec892e4779986fefd0b8ce5273a38952ee050f1dc5dda487cf80484dd0af21644a26fd100"
    , 16)
_PM1_R2500 = int(
    "19240a4367d8fee210960fb2c8885c79cf6e3a4d8ec9ed5a73c8bfd4930816350f31165f7e86624c7c06f43d7081619d"
    "f3a3987d48e2b6f4f2ac0efd9691e74bee9d40ae0f9fe57985df6cf9b77073771f1aa985f944badfb7d9c1d18c4eb4b5"
    "14354998763a5ba0d9db578eb822c9ea066bccbf3a532ae53104127a2b96eaf5520a4ad7b9b54e13c782744314eec3f4"
    "8b5e1cb56f40c2a3027492bcdb260168f3bb6d4ad4c1594dba2ff90a1e82e988697bbe7719a7606d8a8078500bf8984d"
    "e876f3a72264a0d70440b43ca7e4a66280b7439c39499a9042527ed239d15a28b047aa984c54882ad316f773fd152c9c"
    "81e97d1513582a4c1b21d772d5fb42e38de3cda030d5675889fd631bdc1b4841c53b689a69a8148c8b90b6f9522594c8"
    "8d14f979dc0b635d19a35095a1412532dcb0fae67000d95011fb3eaffbe1be6b510645bbe9f7a1d57eeb1589334e8a0f"
    "8cbb969b6f813723bb10198f9bd4a1a9c0bc11002b0aaa1e8"
    , 16)
_PM1_R5000 = int(
    "46f29c7b7f4901d2051dd37c7373501a6e20a009d7c282ca4613d553d20bae18aaac02b734b581144842301fa9cea549"
    "b48358d85227faf0e6ac66697d0fc7a2ea6ddbb664df65e75a33e8504cc8c59a403bc1d873d6c1720091e19c9a05b7f9"
    "fb3ec3460b69294c3cd92bfde13a8afe23b6f3fd021c3d2f8f5797c9fd21284049f5d34068c5fcc7b028634506671830"
    "08a7d26a3094d5f3087bfe2f1e1e0ae9c791bfa71e1723b7ea54413f90311ea58dbe1204ceca04eecdea742708a6237c"
    "14ee787e43a10414e0b984c491c03945492a486ef47cc80137aecb16100af71a6380a6ffd63deec67fac9c78ddab5d03"
    "89912fd05fa66efc44a4331e4f2fb9cb6843243675f1ba7a15b34ccb949c4580264491636cdccd5f52c467947c27bb22"
    "259a9e1186d185f9074748e3fb6fb4e7bac5d0c87d938fc487dc483ebf8cc3346191a2526951f629d6c02fb82776a585"
    "f8971f481d1578855440d24b3f6d28c6742c8374c615f52f07812bd8b9c9d979ae0733b8b930132fde4e87135df0da0e"
    "e03962d764121514559b90cbe1cd4229b7a5512fe05d889021b12ecdbb1e755a789e6c678e8f07476a9de6cd6cc97f5c"
    "e4dbed602f63b00d36f94c12a89880baf34f76"
    , 16)

# Deterministic Miller-Rabin bases for every n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """Return a nontrivial factor of composite n (deterministic)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                if r - k >= 128:
                    # Unrolled by four: q is reduced mod n only every
                    # fourth step, which measured faster than every step.
                    for _ in range(32):
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        y = (y * y + c) % n
                        q *= x - y
                        q %= n
                else:
                    for _ in range(r - k):
                        y = (y * y + c) % n
                        q = (q * (x - y)) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g



def _pollard_pm1(m):
    """Pollard p-1 stage 1 with C-speed built-in pow.

    Returns a nontrivial factor of m, or None.  Bounds grow with the
    size of m because rho's expected cost grows with the smallest
    factor while each stage's pow cost is fixed: measured split rates
    on random semiprimes make stage 500 worthwhile from 2^44 up,
    extending to 2500 from 2^54, and to 5000 from 2^60.
    """
    a = pow(2, _PM1_E500, m)
    g = gcd(a - 1, m)
    if g == 1 and m >= (1 << 54):
        a = pow(a, _PM1_R2500, m)
        g = gcd(a - 1, m)
        if g == 1 and m >= (1 << 60):
            a = pow(a, _PM1_R5000, m)
            g = gcd(a - 1, m)
    if 1 < g < m:
        return g
    return None


def _split(n, out):
    """Append the prime factors of n (>1, no factor below 1000) to out."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = None
        # Only spend p-1 stages when rho would actually be slow: no
        # prime factor below 10000 (one gcd against the primorial)
        # and m large enough for the stage bounds above.
        if m >= (1 << 44) and gcd(m, _PRIMORIAL_10K) == 1:
            d = _pollard_pm1(m)
        if d is None:
            d = _brent(m)
        stack.append(d)
        stack.append(m // d)


def factor(n):
    out = []
    m = n
    for prod, members in _CHUNKS:
        if m == 1:
            break
        # Every prime factor of m is at least members[0] here (smaller
        # primes are already divided out), so m below its square is
        # prime and the remaining chunks can be skipped.
        if members[0] * members[0] > m:
            break
        if gcd(m, prod) == 1:
            continue
        for p in members:
            if p * p > m:
                break
            while m % p == 0:
                out.append(p)
                m //= p
            if m == 1:
                break
    if m > 1:
        _split(m, out)
    out.sort()
    return out


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    if os.path.isdir("/input"):
        names = sorted(os.listdir("/input"))
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", out_name), "wb") as fh:
            fh.write(solve(data))
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
