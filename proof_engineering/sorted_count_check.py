"""Deterministic sparse-table checker with sort/merge joins.

Independent of CountPlan.count_join and verify_count. The compiled plan,
including leaf dimensions and linear maps, is still trusted Python code.
"""


def parity_dot(a, b):
    return (a & b).bit_count() % 2


def join(left, right, rule):
    _, _, checks, split = rule
    ls = sorted((tuple(parity_dot(key, x) for x, _ in checks), key, count)
                for key, count in left)
    rs = sorted((tuple(parity_dot(key, y) for _, y in checks), key, count)
                for key, count in right)
    terms = []
    i = j = 0
    while i < len(ls) and j < len(rs):
        if ls[i][0] < rs[j][0]:
            i += 1
            continue
        if rs[j][0] < ls[i][0]:
            j += 1
            continue
        signature = ls[i][0]
        ii, jj = i+1, j+1
        while ii < len(ls) and ls[ii][0] == signature:
            ii += 1
        while jj < len(rs) and rs[jj][0] == signature:
            jj += 1
        for a_index in range(i, ii):
            _, a, ac = ls[a_index]
            for b_index in range(j, jj):
                _, b, bc = rs[b_index]
                key = sum((parity_dot(a, x) ^ parity_dot(b, y))*2**h
                          for h, (x, y) in enumerate(split))
                terms.append((key, ac*bc))
        i, j = ii, jj
    terms.sort()
    output = []
    for key, count in terms:
        if output and output[-1][0] == key:
            output[-1] = (key, output[-1][1] + count)
        else:
            output.append((key, count))
    return output


def verify_tables(plan, tables, expected):
    if type(expected) is not int or not 0 <= expected <= 2**plan.n:
        return False
    if type(tables) is not list:
        return False
    if plan.trivial:
        return tables == [] and expected == 0
    if len(tables) != len(plan.rules):
        return False
    validated = []
    for v, ((d, rule, internal), node, table) in enumerate(zip(plan.rules, plan.nodes, tables)):
        if type(table) is not list or len(table) > 2**d:
            return False
        cap = 2**(len(node[0])-d)
        canonical = []
        last = -1
        for cell in table:
            if not isinstance(cell, (list, tuple)) or len(cell) != 2:
                return False
            key, count = cell
            if (type(key) is not int or not last < key < 2**d or
                    type(count) is not int or not 0 < count <= cap):
                return False
            last = key
            canonical.append((key, count))
        if internal:
            if canonical != join(validated[rule[0]], validated[rule[1]], rule):
                return False
        else:
            base, forbidden = plan.leaf_counts[v]
            if len(canonical) != 2**d - int(base == 1 and forbidden is not None):
                return False
            if any(count != base - int(key == forbidden) for key, count in canonical):
                return False
        validated.append(canonical)
    return (validated[-1][0][1] if validated[-1] else 0) == expected
