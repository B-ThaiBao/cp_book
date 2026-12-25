/**
 * FLOOR_DIV and CEIL_DIV !!!
 *
 * Usage: a and b are integers (can be negative), b != 0
 *  * floor_div(a, b): round a / b down, floor_div(- 7, 2) = - 4 (but - 7 / 2 = - 3 in C++)
 *  * ceil_div(a, b): round a / b up, ceil_div(7, 2) = 4
**/
template <typename T, typename U>
static inline typename std::common_type<T, U>::type floor_div(const T &a, const U &b) {
	return a / b - ((a ^ b) < 0 && a % b != 0);
}

template <typename T, typename U>
static inline typename std::common_type<T, U>::type ceil_div(const T &a, const U &b) {
	return a / b + ((a ^ b) > 0 && a % b != 0);
}
