"""MVC via complement max-clique Tomita solver + König's bipartite matching; split on components."""
import sys


def best_is_via_clique(nc, adj):
    """Compute max independent set of graph (nc nodes, bitmask adjacency) by
    finding max clique in the complement graph using Tomita-style exact algorithm.
    
    For nc ≤ 40 this works because Python handles arbitrary ints.
    We use a branch-and-bound approach on the clique problem.
    """
    if nc == 0:
        return 0
    # Build complement: edge exists in comp iff NOT in adj
    comp = [((1 << nc) - 1 ^ (adj[i] | (1 << i))) for i in range(nc)]

    best = [0]

    def solve(current_clique, candidates):
        """Find max clique within 'candidates' subset given 'current_clique' already done."""
        if not candidates:
            size = cnt_bits(current_clique)
            if size > best[0]:
                best[0] = size
            return
        # Upper bound: current bits + candidates popcount
        rem = cnt_bits(candidates)
        if cnt_bits(current_clique + rem) <= best[0]:
            return

        # Pick pivot with max degree in candidate set to minimize branching
        pivot = 0
        max_deg = -1
        for b in _iter_bits(candidates):
            d = cnt_bits(comp[b] & candidates)
            if d > max_deg:
                pivot = b
                max_deg = d

        # Branch: include or exclude pivot (standard color-coding approach)
        # For efficiency, iterate candidates not connected to pivot as "include" candidates
        candidates_not_connected_to_pivot = candidates & ~comp[pivot]
        
        # We process by trying to INCLUDE each node from candidates_not_connected_to_pivot
        # This is more efficient than the two-branch approach for dense graphs
        
        # Actually, use standard Tomita branching on first candidate
        first_c = _lsb(candidates)
        fc_bit = 1 << first_c

        # Branch 1: INCLUDE first_c in clique
        new_candidates_1 = candidates & comp[first_c] & ~(fc_bit - 1)
        solve(current_clique | fc_bit, new_candidates_1)

        # Branch 2: EXCLUDE first_c from clique (it won't be added)
        # but first_c might still help cover later decisions... 
        # Standard Tomita just removes fc from candidates and tries others
        solve(current_clique, candidates ^ fc_bit)

    # Sort vertices by degree descending for better pruning in initial call
    degs = sorted(range(nc), key=lambda i: cnt_bits(adj[i]), reverse=True)
    
    solve(0, (1 << nc) - 1)
    return best[0]


def _iter_bits(x):
    """Yield bit positions set in x."""
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def lsb(x):
    """Position of least significant bit."""
    if x == 0:
        return -1
    return (x & -x).bit_length() - 1


# Alias for compatibility with existing call pattern
lsb_bit = lsb


def cnt_bits(x):
    """Count set bits in non-negative integer x."""
    c = 0
    while x:
        c += 1
        x &= x - 1
    return c


def max_matching(left_adj, n_left, nr_sz):
    """Kuhn's DFS augmenting path matching for bipartite graphs.
    left_adj[i] = set of right-side neighbor indices (0..nr_sz-1).
    nr_sz: number of distinct possible right-node IDs (typically nc_c).
    
    Returns the size of the maximum matching."""
    match_r = [-1] * (nr_sz + 2)
    vis_tok = [0] * (nr_sz + 2)

    def augment(src, tok):
        for nbr in left_adj[src]:
            if vis_tok[nbr] != tok:
                vis_tok[nbr] = tok
                m = match_r[nbr]
                if m == -1 or augment(m, tok):
                    match_r[nbr] = src
                    return True
        return False

    count = 0
    for s in range(n_left):
        count += (1 if augment(s, s + 1) else 0)
    return count


def check_bip(nc, adj_m):
    """Check bipartiteness via BFS coloring. Return (is_bip, colors array or None)."""
    col = [-1] * nc
    for start in range(nc):
        if col[start] >= 0:
            continue
        col[start] = 0
        q = [start]
        qi = 0
        while qi < len(q):
            u_n = q[qi]; qi += 1
            c_u = col[u_n]
            adj_uu = adj_m[u_n] & ~(1 << u_n)
            for j in range(nc):
                if (adj_uu >> j) & 1:
                    if col[j] == -1:
                        col[j] = 1 - c_u
                        q.append(j)
                    elif col[j] == c_u:
                        return False, None
    return True, col


def best_is(nc, adj_m):
    """Find maximum independent set via complement max clique."""
    if nc == 0:
        return 0

    # Use Tomita-style exact max clique on the complement graph
    # For efficiency with nc up to ~40, use branch-and-bound with degree-based ordering
    
    best = [0]
    
    def cnt_pop(x):
        c = 0
        while x:
            c += 1
            x &= x - 1
        return c

    # Build complement of adj (complement has edge iff original doesn't)
    comp_adj = [((1 << nc) - 1 ^ (adj_m[i] | (1 << i))) for i in range(nc)]

    def clique_solve(cur_mask, cand_set):
        """Find max clique within candidates, starting with cur_mask already in it."""
        if not cand_set:
            sz = cnt_pop(cur_mask)
            if sz > best[0]:
                best[0] = sz
            return

        # Fast bound: popcount(cur_mask) + popcount(cand_set) <= best? skip.
        cur_bits = cnt_pop(cur_mask)
        cand_bits = cnt_pop(cand_set)
        if cur_bits + cand_bits <= best[0]:
            return

        # Heuristic: pick vertex with highest degree in candidate set as pivot.
        # Pivoting on high-degree nodes maximizes pruning (fewer candidates left).
        piv = -1; max_d = -1
        temp_c = cand_set
        while temp_c:
            b_p = (temp_c & -temp_c).bit_length() - 1
            d_p = cnt_pop(comp_adj[b_p] & cand_set)
            if d_p > max_d:
                piv = b_p; max_d = d_p
            temp_c &= ~(1 << b_p)

        # Branch on pivot: try including it first (reduces candidates more aggressively).
        new_cand_include = cand_set & comp_adj[piv]
        clique_solve(cur_mask | (1 << piv), new_cand_include)
        if cnt_pop(cand_set ^ (1 << piv)) + cur_bits > best[0]:
            clique_solve(cur_mask, cand_set ^ (1 << piv))

    clique_solve(0, (1 << nc) - 1)
    return best[0]


def solve_gr(N_i, edges_in):
    """Solve min vertex cover for one graph. Returns integer."""
    if N_i == 0 or not edges_in:
        return 0

    adj = [0] * N_i
    edge_set = set()

    for u_e, v_e in edges_in:
        if u_e == v_e:
            continue
        key_e = (min(u_e, v_e), max(u_e, v_e))
        if key_e not in edge_set:
            edge_set.add(key_e)
            adj[u_e] |= 1 << v_e
            adj[v_e] |= 1 << u_e

    # Union-Find for connected components
    parent = list(range(N_i))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        pa, pb = find(a), find(b)
        if pa != pb:
            parent[pa] = pb

    for (eu_2, ev_2) in edge_set:
        union(eu_2, ev_2)

    comps_dict = {}
    for idx_i in range(N_i):
        root_r = find(idx_i)
        if root_r not in comps_dict:
            comps_dict[root_r] = []
        comps_dict[root_r].append(idx_i)

    total_vc = 0
    for comp_list in comps_dict.values():
        nc_c = len(comp_list)
        if nc_c <= 1:
            continue
        sorted_nodes = sorted(comp_list)
        node_map = {v_n: ii_k for ii_k, v_n in enumerate(sorted_nodes)}

        # Build compact adjacency (bitmasks within this component)
        ca_comp = [0] * nc_c
        for u_node in sorted_nodes:
            ui_idx = node_map[u_node]
            adj_u = adj[u_node]
            for j_node in range(N_i):
                if (adj_u >> j_node) & 1 and j_node in node_map:
                    ca_comp[ui_idx] |= 1 << node_map[j_node]

        # Try bipartite first (König's theorem)
        is_bip, colors = check_bip(nc_c, ca_comp)
        if is_bip:
            assert colors is not None
            left_nodes = [i_x for i_x in range(nc_c) if colors[i_x] == 0]
            right_set = set(i_x for i_x in range(nc_c) if colors[i_x] == 1)

            lr_adj_map = []
            for l_n in left_nodes:
                nbrs_in_r = set()
                adj_l = ca_comp[l_n] & ~(1 << l_n)
                for j_r in range(nc_c):
                    if (adj_l >> j_r) & 1 and j_r in right_set:
                        nbrs_in_r.add(j_r)
                lr_adj_map.append(nbrs_in_r)
            matching_sz = max_matching(lr_adj_map, len(left_nodes), nc_c)
            total_vc += matching_sz
        else:
            # Non-bipartite: VC = |V| - max independent set
            is_val = best_is(nc_c, ca_comp)
            total_vc += (nc_c - is_val)

    return total_vc


def main():
    raw_data = sys.stdin.buffer.read().decode('ascii')
    lines_in = raw_data.strip().split('\n')
    ptr_i = 0

    T_val = int(lines_in[ptr_i]); ptr_i += 1
    results_out = []

    for _ in range(T_val):
        nv_t, me_u = map(int, lines_in[ptr_i].split()); ptr_i += 1
        edges_list = []
        for _j in range(me_u):
            eu_r, ev_e = map(int, lines_in[ptr_i].split()); ptr_i += 1
            edges_list.append((eu_r, ev_e))
        results_out.append(str(solve_gr(nv_t, edges_list)))

    sys.stdout.write('\n'.join(results_out) + '\n')


if __name__ == '__main__':
    main()
