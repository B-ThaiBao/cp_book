/**
 * Z_FUNCTION !!!
 *
 * Usage: z_function z(S); with S is string or vector
 *  * z[i]: longest common prefix of S and S[i ... N - 1], but z[0] = 0
 *  * z.compress(): return min K such that S is S[0 ... K - 1] repeated N / K times
 *  * z.count_prefix(): return res, res[i] is number of occurrences of S[0 ... i] in S
 *  * Find string T in S: z_function z(T + '#' + S); -> S[i ...] starts with T if
 *    z[|T| + 1 + i] = |T| ('#' must not be in both of them)
 *
 * NOTE: compress(M) for the prefix of length M < N is wrong now
 *
 * Time: O(N)
**/
struct z_function : public std::vector<int> {
	template <typename String> inline void build(const String &S) {
		int N = int(S.size());
		this->assign(N, 0);
		for (int i = 1, l = 0, r = 0; i < N; i++) {
			this->at(i) = (i > r ? 0 : std ::min(r - i + 1, this->at(i - l)));
			while (i + this->at(i) < N && S[this->at(i)] == S[i + this->at(i)])
				this->at(i)++;
			if (i + this->at(i) - 1 > r) {
				l = i;
				r = i + this->at(i) - 1;
			}
		}
	}

	z_function() {}
	template <typename String> z_function(const String &S) { this->build(S); }

	constexpr int compress(int N = -1) const {
		if (N == - 1) N = int(this->size());
		for (int i = 1; i < N; i++) {
			if (N % i == 0 && i + this->at(i) == N) return i;
		}
		return N;
	}

	inline std::vector<int> count_prefix() const {
		int N = int(this->size());
		std::vector<int> res(N + 1);
		for (int i = 1; i < N; i++) {
			if (this->at(i) >= 1) ++res[this->at(i) - 1];
		}
		res.back()++;
		for (int i = N - 1; i >= 0; --i) {
			res[i] += res[i + 1];
		}
		res.pop_back();
		return res;
	}
};
