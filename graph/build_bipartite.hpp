/**
 * BUILD_BIPARTITE !!!
 *
 * Usage: auto side = build_bipartite(g); with g is an undirected graph
 *  * side[u]: partition of node u (0 or 1), 2 ends of each edge are in different partitions
 *  * side.empty(): g is not bipartite (there's an odd cycle)
 *
 * Time: O(V + E)
**/
template <typename T> std::vector<int8_t> build_bipartite(const T& g) {
	const auto& N = g.V;
	std::vector<int8_t> side(N, 2);
	std::vector<int> q; q.reserve(N);
	for (int u = 0; u < N; ++ u) {
		if (side[u] == 2) {
			q.push_back(u);
			side[u] = 0;
			for (int beg = 0; beg < int(q.size()); beg ++) {
				const auto& node = q[beg];
				for (const auto& id : g.adj[node]) {
					if (g.is_ignore(id)) continue;
					auto v = g(node, id);
					if (side[v] == 2) {
						side[v] = side[node] ^ 1;
						q.push_back(v);
					} else if (side[node] == side[v]) {
						// Graph doesn't satisfied. We return empty vector
						return std::vector<int8_t>();
					}
				}
			}
		}
	}
	return side;
}