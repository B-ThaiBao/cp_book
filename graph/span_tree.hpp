/**
 * SPAN TREE (Kruskal) !!!
 *
 * Requires: disjoint_set_size (ds/disjoint_set.hpp) and edges must have `cost`
 *
 * Usage: int64_t sum = 0; auto ids = build_span_tree(g, sum);
 *  * ids: ids of edges in the min span tree (span forest if g is not connected)
 *  * sum: total cost of these edges, must be init before because it's only added
 *  * For max span tree: build_span_tree(g, sum, std::greater<>());
 *
 * NOTE: In the min span tree (mst), the max weight on the path from node u to v is the min one
 * compared to every other path from u to v in the real graph
 * See: https://codeforces.com/blog/entry/100666?#comment-893646
 *
 * Time: O(E * log(E))
**/
template <typename G, typename T, typename Comp = std::less<>>
std::vector<int> build_span_tree(const G& g, T& sum_cost, const Comp& comp = Comp()) {
	std::vector<int> order(g.edges.size());
	std::iota(order.begin(), order.end(), 0);
	std::sort(order.begin(), order.end(), [&](const int& a, const int& b) {
		return comp(g.edges[a].cost, g.edges[b].cost);
	});
	disjoint_set_size dsu(g.V);
	std::vector<int> res; res.reserve(order.size());
	for (const auto& id : order) {
		if (g.is_ignore(id)) continue;
		const auto& e = g.edges[id];
		if (dsu.merge(e.from, e.to)) {
			res.push_back(id); sum_cost += e.cost;
		}
	}
	return res;
}
