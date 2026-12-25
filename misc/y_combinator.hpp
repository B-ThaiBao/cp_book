/**
 * Y_COMBINATOR !!!
 *
 * Description: write recursive lambda without std::function
 *
 * Usage:
 *  auto dfs = std::y_combinator([&](auto&& dfs, int u) -> void {
 *      for (const int& v : adj[u]) dfs(v);
 *  });
 *  dfs(0);
 *
 * NOTE: Should write the return type (-> void, -> int, ...) because the compiler can't deduce it if
 * the lambda calls itself before the first return
**/
namespace std {

template <class Fun> struct y_combinator_result {
	Fun fun_;

	template <class T>
	explicit y_combinator_result(T &&fun): fun_(std::forward<T>(fun)) {}

	template<class ...Args> decltype(auto) operator()(Args &&...args) {
		return fun_(std::ref(*this), std::forward<Args>(args)...);
	}
};

template <class Fun> decltype(auto) y_combinator(Fun &&fun) {
	return y_combinator_result<std::decay_t<Fun>>(std::forward<Fun>(fun));
}

} // namespace std