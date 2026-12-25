#include <ext/pb_ds/assoc_container.hpp>

/**
 * ORDER_STATISTIC !!!
 *
 * Description: same as std::set and std::map but also supports finding by order (based on pb_ds),
 * each operation is O(log(N))
 *
 * Usage:
 *  * order_statistic_set<K> s; order_statistic_map<K, V> mp;
 *  * s.find_by_order(idx): return iterator of the idx-th element (0-indexed), s.end() if idx >= size
 *  * s.order_of_key(key): return number of elements that are strictly smaller than key
 *  * For decreasing order: order_statistic_set<K, std::greater<K>> s;
 *  * For multiset: keep pair {value, index} in the set (each element has a different index)
**/
template <typename K, typename V, typename Comp = std::less<K>>
using order_statistic_map = __gnu_pbds::tree<
	K, V, Comp,
	__gnu_pbds::rb_tree_tag,
	__gnu_pbds::tree_order_statistics_node_update
>;
template <typename K, typename Comp = std::less<K>>
using order_statistic_set = order_statistic_map<K, __gnu_pbds::null_type, Comp>;
