"""最小周期を二つ指定した場合の三地点ずつの識別。標準ライブラリのみ。"""
from argparse import ArgumentParser
from math import gcd


def can_hide(n, lag, p, q):
    """最小周期 p と q から同一の全記録を作れるとき True。"""
    if n < 3 or lag < 0 or min(p, q) < 1 or p == q:
        raise ValueError("地点数は3以上、遅れは非負、周期は相異なる正の整数")
    p, q = sorted((p, q))
    if n <= lag + 1:
        return True
    if n > 2*lag - 2:
        return False

    slack = lag - (n+1)//2
    if p == 1:
        return q != 2 and not (slack == 1 and q == 3 and lag % 3 == 1)
    if slack >= 2 or gcd(p, q) > 1:
        return True

    # 両方の位相がどちらの歩幅でも動く場合。
    if lag % p not in (0, p-1):
        if lag % q not in (0, q-1):
            return lag % (p*q) not in (1, p*q-2)
        p, q = q, p

    # 一方を止められる場合。必要なら両座標を反転する。
    step = lag if lag % p == 0 else -lag-1
    if gcd(step, q) > 1:
        return True
    if p == 2:
        return step % q not in (q-1, q-2, (q-1)//2)
    jump = (1 + pow(step, -1, q)) % q
    if jump == 0:
        return False
    if jump == q-1:
        return p*((q-1)//4) > q
    if jump == 2:
        return q >= 5 and (p, q) != (3, 5)
    return not (p == 3 and q in (7, 8) and jump == q-2)


def primitive(word):
    """成分名を読んだ列の最小周期が列長に等しいか。"""
    return all(word[d:] != word[:-d]
               for d in range(1, len(word)) if len(word) % d == 0)


def cycle(p, q, step):
    """互いに素な p,q で閉路を直接列挙し、条件を満たす最初のものを返す。"""
    if gcd(p, q) != 1 or min(p, q) < 2:
        raise ValueError("閉路の列挙は互いに素な2以上の周期用")
    size = p*q
    stack = [(0, tuple(range(p+q)), ())]
    while stack:
        t, labels, path = stack.pop()
        if t in path:
            if t == 0:
                return path
            continue
        x, y = labels[t % p], labels[p+t % q]
        if x != y:
            labels = tuple(x if c == y else c for c in labels)
            if (len(set(labels)) < 3 or not primitive(labels[:p])
                    or not primitive(labels[p:])):
                continue
        for increment in (step+1, step):
            stack.append(((t+increment) % size, labels, path+(t,)))
    return None


def skips_axes(p, q, step):
    """零位相を両方で避ける閉路の有無。出発できる点だけを残す。"""
    size = p*q
    rest = {t for t in range(size) if t % p and t % q}
    while rest:
        more = {t for t in rest if (t+step) % size in rest
                or (t+step+1) % size in rest}
        if rest == more:
            return True
        rest = more
    return False


def finite_cases():
    """一般の証明から残る有限範囲を、上の閉形式を使わず判定。"""
    for p, q, step in [(3, 5, 6), (3, 7, 9), (3, 8, 21)]:
        print("一方の位相が止まる場合", p, q, step, cycle(p, q, step))

    for p in (3, 4, 5):
        count = 0
        for q in range(p+1, 50 if p == 3 else 12):
            if gcd(p, q) != 1:
                continue
            size = p*q
            for k in range(2, size-2):
                if k % p in (0, p-1) or k % q in (0, q-1):
                    continue
                count += 1
                if p == 3:
                    if any(d % 3 and (-k*d) % size <= d for d in range(1, q)):
                        continue
                elif skips_axes(p, q, k):
                    continue
                print("閉路を直接取る場合", p, q, k, cycle(p, q, k))
        print("調べた剰余数", p, count)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("values", type=int, nargs="*", metavar="整数",
                        help="地点数 最大遅れ 最小周期1 最小周期2")
    parser.add_argument("--finite", action="store_true", help="証明の有限部分を再現")
    args = parser.parse_args()
    if args.finite:
        finite_cases()
    elif len(args.values) != 4:
        parser.error("地点数、最大遅れ、二つの最小周期を指定してください")
    else:
        print("同じ記録法則を作れる" if can_hide(*args.values) else "必ず区別できる")
