/**
 * HALF PLANE INTERSECT !!!
 *
 * Usage: Half plane is the left side of each line. Return std::vector hp: all edge indices of half
 * plane intersect in ccw order (unbounded region can also return some edges). To check the region:
 *  * sz(hp) >= 3 && cross(dir(pls[hp[i]]), dir(pls[hp[i + 1]])) > 0 with all i (hp is cyclic):
 *    bounded region (area can be 0)
 *  * Otherwise, it is an unbounded region or an empty region. If you want to distinguish them, add
 *    4 half planes of a very big bounding box first -> it is always an empty region in this case
 *
 * Properties:
 *  * Visibility region (kernel) of arbitrary polygon.
 *  * Find biggest radius of circle inside convex polygon by binary search and move half plane by r.
 *  * Solve 2D LP: find feasible region -> binary search based on tangent vector of LP objective.
 *
 * NOTE:
 *  * Please sort the edge indices by angle in ccw order before call half_plane_intersect(pls, order)
 *  * Type of line must hold up to x ^ 4 of point coordinates
**/
template <typename Vector, typename Order>
static inline std::vector<int> half_plane_intersect(const Vector& pls, const Order& order) {
	std::deque<int> q;
	auto is_not_good = [&](const auto& u, const auto& v, const auto& t) -> bool {
		// t doesn't contain the intersection point of u and v
		auto du = dir(u), dv = dir(v), dt = dir(t);
		auto s = cross(du, dv);
		if (s == 0) return false;
		auto p = cross(dt, u[0] * s + du * cross(v[0] - u[0], dv) - t[0] * s);
		return s > 0 ? p < 0 : p > 0;
	};
	for (const auto& o : order) {
		while (int(q.size()) > 1 && is_not_good(pls[q.end()[-2]], pls[q.back()], pls[o])) q.pop_back();
		while (int(q.size()) > 1 && is_not_good(pls[q.front()], pls[q[1]], pls[o])) q.pop_front();
		// Now we need to handle with special case: parallel half planes
		if (int(q.size()) > 0) {
			auto du = dir(pls[q.back()]), dv = dir(pls[o]);
			if (cross(du, dv) == 0) {
				if (dot(du, dv) > 0) {
					// Same direction
					if (cross(du, pls[o][0] - pls[q.back()][0]) > 0) q.back() = o;
				} else {
					// Opposite direction
					auto c = cross(du, pls[o][0] - pls[q.back()][0]);
					if (c <= 0) q.push_back(o);
					else q.pop_back();
				}
			} else q.push_back(o);
		} else q.push_back(o);
	}
	while (int(q.size()) > 2 && is_not_good(pls[q.end()[-2]], pls[q.back()], pls[q.front()])) q.pop_back();
	while (int(q.size()) > 2 && is_not_good(pls[q.front()], pls[q[1]], pls[q.back()])) q.pop_front();
	return {q.begin(), q.end()};
}
