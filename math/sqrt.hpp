/**
 * FLOOR_SQRT and CEIL_SQRT !!!
 *
 * Babylonian sqrt method: https://www.codeabbey.com/index/wiki/square-root-approximation
 *
 * Usage: N is an integer, there's no floating-point error
 *  * floor_sqrt(N): max x such that x * x <= N
 *  * ceil_sqrt(N): min x such that x * x >= N
 *
 * NOTE: N must be <= numeric_limits<T>::max() - 2, otherwise it's overflow
**/
template <typename T> static constexpr T floor_sqrt(const T& N) {
#ifdef _GLIBCXX_DEBUG
	assert(N >= 0);
#endif
	if (N == 0) return 0;
	T a = N;
	while (true) {
		T b = N / a;
		if (a - b <= 1) return b;
		a = (a + b + 1) >> 1;
	}
}

template <typename T> static constexpr T ceil_sqrt(const T& N) {
#ifdef _GLIBCXX_DEBUG
	assert(N >= 0);
#endif
	if (N == 0) return 0;
	T a = N;
	while (true) {
		T b = N / a;
		if (a - b <= 1) return b * b < N ? b + 1 : b;
		a = (a + b + 1) >> 1;
	}
}
