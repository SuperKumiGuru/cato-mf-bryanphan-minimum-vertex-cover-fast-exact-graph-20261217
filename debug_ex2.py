from main import check_bip, best_is, max_matching

def solve_graph(nv, edges):
    adj = [set() for _ in range(nv)]
    valid_edges = []
    for u, v in edges:
        if 0 <= u < nv and 0 <= v < nv:
            adj[u].add(v)
            adj[v].add(u)
            valid_edges.append((u,v))
    
    # Connected components via BFS
    seen = [False]*nv
    comps = []
    for i in range(nv):
        if seen[i]:
            continue
        comp_nodes = []
        q = [i]
        qi = 0
        while qi < len(q):
            u = q[qi]; qi += 1; seen[u] = True; comp_nodes.append(u)
            for nb in adj[u]:
                if not seen[nb]:
                    seen[nb] = True; q.append(nb)
        comps.append(comp_nodes[:] if len(comp_nodes) > 1 else None)
    # Filter to only multi-node components (isolated vertices skip)
    actual_comps = [c for c in comps if c and len(c) > 1]
    
    total_vc = 0
    info = []
    for ci, comp_v in enumerate(actual_comps):
        nc_c = len(comp_v)
        vi_map = {v: i for i, v in enumerate(comp_v)}
        ca_comp = [0]*nc_c
        for v in comp_v:
            for nb in adj[v]:
                if nb in vi_map:
                    ca_comp[vi_map[v]] |= 1 << vi_map[nb]
        
        is_bip, colors = check_bip(nc_c, ca_comp)
        if is_bip and nc_c <= 20:  # bipartite
            left_set = sorted(i for i in range(nc_c) if colors[i] == 0)
            right_set = set(i for i in range(nc_c) if colors[i] == 1)
            
            lr_map_adjs = []
            for ln in left_set:
                nbrs = [j for j in range(nc_c) if (ca_comp[ln] >> j) & 1 and j in right_set]
                lr_map_adjs.append(set(nbrs))
            
            matching = max_matching(lr_map_adjs, len(left_set), nc_c)
            total_vc += matching
            info.append(f'bipt:sz={nc_c} left_n={len(left_set)} match={matching}')
        else:
            mis = best_is(nc_c, ca_comp)
            vc_c = nc_c - mis
            total_vc += vc_c
            info.append(f'sub:sz={nc_c} MIS={mis} VC={vc_c}')
    
    return total_vc, info

# Read input
data = open('../kit/examples/input/ex2-edges.in').read().strip()
lines_out = open('../kit/examples/reference/ex2-edges.out').read().strip()
ref_anses = [int(x) for x in lines_out.split('\n')]


data_lines = data.split('\n')
ptr = 0
T = int(data_lines[ptr]); ptr += 1

errors = 0
for g in range(T):
    nv, me = map(int, data_lines[ptr].split()); ptr += 1
    edges_g = []
    for _ in range(me):
        u_r, v_e = map(int, data_lines[ptr].split()); ptr += 1
        edges_g.append((u_r, v_e))
    
    vc_calc, comp_info = solve_graph(nv, edges_g)
    ref_vc = ref_anses[g] if g < len(ref_anses) else -1
    
    status = 'OK' if vc_calc == ref_vc else f'MISMATCH calc={vc_calc} ref={ref_vc}'
    if vc_calc != ref_vc:
        errors += 1
        print(f"Graph {g}: N={nv} M={me} -> my_vc={vc_calc} ref_vc={ref_vc} {status}")
        for ci in comp_info:
            print(f"   {ci}")

print(f"\nTotal errors: {errors}/{T}")
