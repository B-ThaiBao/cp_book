/**
 * REVERSE_ARGS !!!
 *
 * Description: swap 2 arguments of a function, std::reverse_args(f)(a, b) = f(b, a)
 *
 * Usage:
 *  * auto g = std::reverse_args(f); with f is any function (lambda, functor, ...) of 2 arguments
 *  * Useful when f isn't commutative but you have to aggregate from right to left (see ds/swag.hpp)
**/
namespace std {

template <typename F> struct reverse_args_t {
	F f;
	template <typename T, typename P> constexpr decltype(auto) operator () (T&& a, P&& b) & {
#if __cpp_lib_invoke >= 201411L
		return std::invoke(f, std::forward<P>(b), std::forward<T>(a));
#else
		return f(std::forward<P>(b), std::forward<T>(a));
#endif
	}
	template <typename T, typename P> constexpr decltype(auto) operator () (T&& a, P&& b) const& {
#if __cpp_lib_invoke >= 201411L
		return std::invoke(f, std::forward<P>(b), std::forward<T>(a));
#else
		return f(std::forward<P>(b), std::forward<T>(a));
#endif
	}
	template <typename T, typename P> constexpr decltype(auto) operator () (T&& a, P&& b) && {
#if __cpp_lib_invoke >= 201411L
		return std::invoke(std::move(f), std::forward<P>(b), std::forward<T>(a));
#else
		return std::move(f)(std::forward<P>(b), std::forward<T>(a));
#endif
	}
	template <typename T, typename P> constexpr decltype(auto) operator () (T&& a, P&& b) const&& {
#if __cpp_lib_invoke >= 201411L
		return std::invoke(std::move(f), std::forward<P>(b), std::forward<T>(a));
#else
		return std::move(f)(std::forward<P>(b), std::forward<T>(a));
#endif
	}
};

template <typename F> constexpr reverse_args_t<std::decay_t<F>> reverse_args(F&& f) {
	return { std::forward<F>(f) };
}

} // namespace std
