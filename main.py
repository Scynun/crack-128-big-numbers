"""Crack 128 Big Numbers: fastest Python factorer.

Strategy
--------
1. Strip every prime factor <= 10000 from all numbers at once with a
   remainder tree against the primorial 10000# (one big-int division
   tree in C instead of per-number trial division).
2. Classify each remaining piece: exact square / cube checks (isqrt
   is C-speed), then deterministic Miller-Rabin with the base set
   tiered by size (2 bases below 9.08e6, 3 below 4.76e9, 5 below
   2.16e12, the 7 Sinclair bases above that, proven below 2^64).
3. Composite pieces go through phased CRT-packed Pollard-Brent rho:
   three walks share one big-int step modulo the product of their
   moduli while the block size is small (easy pieces peel off), then
   the hard survivors continue as single Brent walks from the state
   they reached, so no work is repeated and no pack waits on its
   slowest member for long.
"""
import os
import sys
from math import gcd, isqrt, prod

PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
# Product of all primes <= 10000 (14277 bits) and <= 1000.
PRIMORIAL_10000 = 0x1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f5a74c244cbbd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b4353d3f9cd3f69d5039256a9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f67093fe0d07594b978c0a3feb900816da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777e2dd1999fda0e9963a42a43566e4e51988673942a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee773d30645958644cc509ba78c6f3ecc4214e6871728f26ba5f9815d57acac2ea80c90ddcb85a7623dcfb9de3f86f52a254fcc35bc590b60d7b7c042fc18d706124b19e9ce36350140758df8781b499fa96fb415fa9bb07d3bb3f9f403bf615a9b872b25648d19cdea9fc929d9f4a56914496d5c8629c969b468e8ac6d196fcfe1286f8877afd579d6aa3a4f8cf056a8158753578a21a49a4af92df820233831b6fe2b14e765c863c0de31f7f9343bc80c8c4a2f0b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8c81a90e26f8c02fd62e97cb6d6aee8368a0160cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29fd7f66c09518def64216d08aa9233495148ec6aa35d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870d0892f3307a1ebd0bf5203f1408327e7ac7ef60e9eafb6b06c4049f76028af618d0996c27d24bff070059ea2601751ef26219e6692754d23f8a2689bfc16b49ac73b5cdbc3a7e5b75f0b035b187541f960b0362196b2d4087b8d2dad1210b042abdc00c098274ef91e3061c78af54081c6d619515c68e0f1db37ecdaba44b6a8381014f7b9dd2215c907a2428e85fe558f8a88a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e439e1e160e8138326d57608edae1d3625d80a4f66848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f96cf30343e46cd0e98f561d17981117223dd110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301415c650c53d7d897488d5364dfdae96a73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368da9bca70b27d1b94ede3971c446950bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba954623ecdab08ddf5e9950544514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d54729393824355f2b44193ff173ebd181ebae4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887008a4d4b04890079044cb932dce5b079845f2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a72f29b8dd9d34b0c0cee332ac9115831264b59dbbd32a087df61f085f4cfad765341410e11d5bce76a4430a6a789facc1bfb46dc5412e1fad589c491e0ba4be2f295685af2afcd6d8d49f804aa8bb585dc3d34da2f9d5857134567438d0ab4e62f254c40eab21274931344e6d31c608a4060ef2b6da6e0966ff163b5d26f1f69bea023ac2c1607879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e688070c78178fdb719774d00287afb693ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5132fc10a42a75c799499c9590503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b777053578f392b02d4f8bea970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958fff4e35df3590fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf571484d7e9c28c472c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480f07b430574813a8cab73d8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d2991f6b7db8c6029f07bb62728391310bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637a96c465c1d32951cf44349a794f66395ebcbc46ec40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7f4105abb2906342d3fbb7b3a68fa4d6db0ff83efac965af7720b7949c3eb52dd2654165f1430955a0f540dc7b79d3dc2112af74004a7a856ee3d854446f3a4d594ec22486745cd1fbc9f4e36827b491bd9452971d780dc37a8590f2efb03619f7df79497aeb8ef8d1d7af0f576758004d9aa573a5d6571a57097741d4e552c46dec2a4ef0660b7471957fc4da8a780ab3e401eeac9e79a4ef2f72098f16129affdd72db08e38af3a2ee0fcca56242b11d5cf8a76bc1b9ac4c518dde57fb8c53680e0099eb459196197104a4d2649ecf35166
PRIMORIAL_1000 = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64, bases tiered by size."""
    if n < 2 or n % 2 == 0:
        return n == 2
    if n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho_single(n, y=2, r=1, c=1):
    """Pollard-Brent rho on one modulus; returns a proper factor.

    Advance steps compose two polynomial steps per modular reduction;
    inner steps batch the gcd product two differences at a time.
    """
    q = 1
    while True:
        x = y
        for _ in range(r // 2):
            y = y * y + c
            y = (y * y + c) % n
        if r & 1:
            y = (y * y + c) % n
        k = 0
        while k < r:
            ys = y
            lim = 128 if r - k > 128 else r - k
            for _ in range(lim // 2):
                y = (y * y + c) % n
                d = x - y
                y = (y * y + c) % n
                q = q * d * (x - y) % n
            if lim & 1:
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            if g > 1:
                if g == n:
                    while True:
                        ys = (ys * ys + c) % n
                        g = gcd(x - ys, n)
                        if g > 1:
                            break
                    if g == n:
                        return rho_single(n, 5, 1, c + 2)
                return g
            k += lim
        r *= 2


def factor_distinct_small(g, out):
    """Append the distinct prime factors of g (squarefree, primes <= 10000)."""
    stack = [g]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        r = isqrt(n)
        if r * r == n:
            stack.append(r)
            continue
        if is_prime(n):
            out.append(n)
            continue
        d = rho_single(n)
        stack.append(d)
        stack.append(n // d)


def remainder_tree_gcds(xs):
    """gcd(x, primorial_10000) for every x, via a product/remainder tree."""
    levels = [xs]
    while len(levels[-1]) > 1:
        lv = levels[-1]
        levels.append([lv[i] * lv[i + 1] if i + 1 < len(lv) else lv[i]
                       for i in range(0, len(lv), 2)])
    rems = [PRIMORIAL_10000 % levels[-1][0]]
    for depth in range(len(levels) - 1, 0, -1):
        lv = levels[depth - 1]
        new = []
        ap = new.append
        for i, r in enumerate(rems):
            ap(r % lv[2 * i])
            if 2 * i + 1 < len(lv):
                ap(r % lv[2 * i + 1])
        rems = new
    return [gcd(x, r) for x, r in zip(xs, rems)]


def crt_merge(ys, ns):
    """Value Y with Y = ys[i] (mod ns[i]); moduli may share factors."""
    x = ys[0]
    m = ns[0]
    for yi, ni in zip(ys[1:], ns[1:]):
        g = gcd(m, ni)
        diff = yi - x
        if diff % g:
            m = m // g * ni
            continue
        inv = pow(m // g, -1, ni // g)
        x = (x + m * ((diff // g * inv) % (ni // g))) % (m // g * ni)
        m = m // g * ni
    return x


def run_pack(pack, r_limit):
    """Run CRT-packed Brent walks for pack until block size exceeds r_limit.

    pack items are [owner, n, mult, y, r]; solved items return as
    (owner, n, mult, factor), unsolved items keep their walk state.
    """
    ns = [t[1] for t in pack]
    mod = prod(ns)
    ys = [t[3] for t in pack]
    y = ys[0] if all(v == ys[0] for v in ys) else crt_merge(ys, ns)
    r = pack[0][4]
    alive = [True] * len(pack)
    solved = []
    failed = []
    q = 1
    c = 1
    while any(alive):
        if r > r_limit:
            break
        x = y
        for _ in range(r // 2):
            y = y * y + c
            y = (y * y + c) % mod
        if r & 1:
            y = (y * y + c) % mod
        k = 0
        while k < r and any(alive):
            ysnap = y
            lim = 128 if r - k > 128 else r - k
            for _ in range(lim // 2):
                y = (y * y + c) % mod
                d = x - y
                y = (y * y + c) % mod
                q = q * d * (x - y) % mod
            if lim & 1:
                y = (y * y + c) % mod
                q = q * (x - y) % mod
            for i in range(len(pack)):
                if not alive[i]:
                    continue
                n = ns[i]
                g = gcd(q, n)
                if g > 1:
                    if g < n:
                        solved.append((pack[i][0], n, pack[i][2], g))
                        alive[i] = False
                    else:
                        xi = x % n
                        yi = ysnap % n
                        gg = 1
                        for _ in range(lim):
                            yi = (yi * yi + c) % n
                            gg = gcd(xi - yi, n)
                            if gg > 1:
                                break
                        if 1 < gg < n:
                            solved.append((pack[i][0], n, pack[i][2], gg))
                            alive[i] = False
                        elif gg == n:
                            failed.append(pack[i])
                            alive[i] = False
                        else:
                            q = 1
            k += lim
        r *= 2
    unsolved = []
    for i, t in enumerate(pack):
        if alive[i]:
            t[3] = y % ns[i]
            t[4] = r
            unsolved.append(t)
    for t in failed:
        t[3] = 5
        t[4] = 1
        unsolved.append(t)
    return solved, unsolved


def solve(xs):
    uniq = list(dict.fromkeys(xs))
    factors = [[] for _ in uniq]
    pieces = []
    if len(uniq) >= 24:
        gs = remainder_tree_gcds(uniq)
        strip_bound_sq = 10000 * 10000
    else:
        # A per-number gcd against the 14277-bit primorial costs far
        # more than the 1380-bit one; small batches strip to 1000.
        gs = [gcd(x, PRIMORIAL_1000) for x in uniq]
        strip_bound_sq = 1000 * 1000
    for i, x in enumerate(uniq):
        g = gs[i]
        rem = x
        if g > 1:
            distinct = []
            gg = g
            for p in PRIMES:
                if p * p > gg:
                    break
                if gg % p == 0:
                    distinct.append(p)
                    while gg % p == 0:
                        gg //= p
            if gg > 1:
                if gg <= 1000 or is_prime(gg):
                    distinct.append(gg)
                else:
                    factor_distinct_small(gg, distinct)
            for p in distinct:
                while rem % p == 0:
                    factors[i].append(p)
                    rem //= p
        if rem > 1:
            pieces.append((i, rem, 1))

    composites = []
    prime_cache = set()
    split_cache = {}

    def classify(piece_list):
        for owner, n, mult in piece_list:
            stack = [(n, mult)]
            while stack:
                n, mult = stack.pop()
                if n == 1:
                    continue
                if n in prime_cache:
                    factors[owner].extend([n] * mult)
                    continue
                if n in split_cache:
                    d = split_cache[n]
                    stack.append((d, mult))
                    stack.append((n // d, mult))
                    continue
                r = isqrt(n)
                if r * r == n:
                    stack.append((r, mult * 2))
                    continue
                if n > 10 ** 12:
                    cr = int(round(n ** (1 / 3)))
                    cube_root = 0
                    for rr in (cr - 2, cr - 1, cr, cr + 1, cr + 2):
                        if rr > 1 and rr * rr * rr == n:
                            cube_root = rr
                            break
                    if cube_root:
                        stack.append((cube_root, mult * 3))
                        continue
                if n <= strip_bound_sq or is_prime(n):
                    prime_cache.add(n)
                    factors[owner].extend([n] * mult)
                else:
                    composites.append([owner, n, mult, 2, 1])

    classify(pieces)
    phases = (32, 128, 512)
    phase_idx = 0
    while composites:
        if phase_idx < len(phases) and len(composites) > 3:
            r_limit = phases[phase_idx]
            phase_idx += 1
            composites.sort(key=lambda t: -t[1])
            unsolved = []
            new_pieces = []
            for s in range(0, len(composites), 3):
                solved, uns = run_pack(composites[s:s + 3], r_limit)
                for owner, n, mult, d in solved:
                    split_cache[n] = d
                    new_pieces.append((owner, d, mult))
                    new_pieces.append((owner, n // d, mult))
                unsolved.extend(uns)
            composites = unsolved
            if new_pieces:
                classify(new_pieces)
        else:
            retry = composites
            composites = []
            new_pieces = []
            for owner, n, mult, y, r in retry:
                d = rho_single(n, y, r)
                split_cache[n] = d
                new_pieces.append((owner, d, mult))
                new_pieces.append((owner, n // d, mult))
            classify(new_pieces)
            phase_idx = 0

    out = {}
    for i, x in enumerate(uniq):
        out[x] = sorted(factors[i])
    return [out[x] for x in xs]


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    try:
        names = [f for f in os.listdir(input_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        case = names[0][:-3]
        with open(os.path.join(input_dir, names[0]), "rb") as fh:
            data = list(map(int, fh.read().split()))
        xs = data[1:1 + data[0]]
        lines = [" ".join(map(str, f)) for f in solve(xs)]
        with open(os.path.join(output_dir, case + ".out"), "w") as fh:
            fh.write("\n".join(lines) + "\n")
    else:
        data = list(map(int, sys.stdin.buffer.read().split()))
        if not data:
            return
        xs = data[1:1 + data[0]]
        lines = [" ".join(map(str, f)) for f in solve(xs)]
        sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
