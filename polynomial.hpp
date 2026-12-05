#pragma once

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

class Polynomial {
public:
	using ld = long double;

	explicit Polynomial(std::vector<ld> poly) : coeffs(std::move(poly)) {}

	std::vector<ld> findRoots() const {
		std::vector<ld> poly = coeffs;

		while (poly.size() > 1 && poly[0] == 0.0L) {
			poly.erase(poly.begin());
		}

		int degree = (int)poly.size() - 1;
		if (degree <= 0) return {};

		poly = normalize(poly);

		std::vector<std::vector<ld>> chain = { poly };
		while (chain.back().size() > 2)
			chain.push_back(derivative(chain.back()));

		std::reverse(chain.begin(), chain.end());


		std::vector<ld> current_roots = { -chain[0][1] / chain[0][0] };

		for (std::size_t step = 1; step < chain.size(); ++step) {
			const std::vector<ld>& current_poly = chain[step];
			const std::vector<ld>& extremums = current_roots;

			std::vector<ld> bounds;
			if (extremums.empty()) {
				bounds.push_back(findLeftBound(current_poly, 0.0L));
				bounds.push_back(findRightBound(current_poly, 0.0L));
			}
			else {
				bounds.push_back(findLeftBound(current_poly, extremums.front()));
				for (ld ext : extremums) {
					bounds.push_back(ext);
				}
				bounds.push_back(findRightBound(current_poly, extremums.back()));
			}

			std::vector<ld> next_roots;
			for (std::size_t i = 0; i + 1 < bounds.size(); ++i) {
				if (hasRoot(current_poly, bounds[i], bounds[i + 1])) {
					ld root = bisect(current_poly, bounds[i], bounds[i + 1]);
					if (next_roots.empty() || fabsl(root - next_roots.back()) > eps * 100) {
						next_roots.push_back(root);
					}
				}
			}

			current_roots = std::move(next_roots);
		}

		return current_roots;
	}

private:
	static constexpr ld eps = 1e-9L;

	std::vector<ld> coeffs;

	static ld findFunc(const std::vector<ld>& func, ld x) {
		ld result = 0.0L;
		for (ld coeff : func) {
			result = result * x + coeff;
		}

		return result;
	}

	static std::vector<ld> normalize(std::vector<ld> func) {
		if (func.empty()) return func;

		auto max_it = std::max_element(func.begin(), func.end(), [](ld a, ld b) { return fabsl(a) < fabsl(b); });
		ld max_val = fabsl(*max_it);

		if (max_val > 0.0L) {
			for (ld& coeff : func)
				coeff /= max_val;
		}

		return func;
	}

	static std::vector<ld> derivative(const std::vector<ld>& func) {
		int n = func.size() - 1;
		std::vector<ld> derivative_func(n);

		for (int i = 0; i < n; ++i) {
			derivative_func[i] = func[i] * (n - i);
		}

		derivative_func = normalize(derivative_func);
		return derivative_func;
	}


	static bool hasRoot(const std::vector<ld>& func, ld l, ld r) {
		ld fl = findFunc(func, l);
		ld fr = findFunc(func, r);
		if (!std::isfinite(fl) || !std::isfinite(fr)) return false;
		if (fabsl(fl) < eps || fabsl(fr) < eps) return true;
		return (fl > 0.0L) != (fr > 0.0L);
	}


	static ld findLeftBound(const std::vector<ld>& func, ld start) {
		int n = func.size() - 1;
		ld f_start = findFunc(func, start);
		if (fabsl(f_start) < eps) return start;

		bool inf_positive = (n % 2 == 0) ? (func[0] > 0.0L) : (func[0] < 0.0L);
		bool start_positive = (f_start > 0.0L);

		if (inf_positive == start_positive)
			return start;

		ld step = 0.1L;
		ld left = start - step;
		while (!hasRoot(func, left, start)) {

			if (!std::isfinite(findFunc(func, left)))
				return left + step;

			start = left;
			step *= 2.0L;
			left -= step;
		}

		return left;
	}


	static ld findRightBound(const std::vector<ld>& func, ld start) {
		ld f_start = findFunc(func, start);
		if (fabsl(f_start) < eps) return start;

		bool inf_positive = (func[0] > 0.0L);
		bool start_positive = (f_start > 0.0L);

		if (inf_positive == start_positive)
			return start;

		ld step = 0.1L;
		ld right = start + step;
		while (!hasRoot(func, start, right)) {

			if (!std::isfinite(findFunc(func, right)))
				return right - step;

			start = right;
			step *= 2.0L;
			right += step;
		}

		return right;
	}


	static ld bisect(const std::vector<ld>& func, ld left, ld right) {
		if (fabsl(findFunc(func, left)) < eps) return left;
		if (fabsl(findFunc(func, right)) < eps) return right;

		while (fabsl(left - right) > eps) {
			ld mid = (left + right) / 2.0L;
			ld f_mid = findFunc(func, mid);

			if (fabsl(f_mid) < eps)
				return mid;

			if ((findFunc(func, left) > 0.0L) == (f_mid > 0.0L))
				left = mid;
			else
				right = mid;
		}

		return (left + right) / 2.0L;
	}
};