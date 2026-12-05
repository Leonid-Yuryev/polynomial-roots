#include <iomanip>
#include <iostream>
#include <vector>
#include "polynomial.hpp"

using namespace std;
using ld = long double;


int main() {
	cout << "Enter degree: ";
	int n;
	if (!(cin >> n) || n < 1) {
		cout << "Invalid degree" << endl;
		return 1;
	}

	vector<ld> func(n + 1);
	cout << "Enter " << n + 1 << " coefficients: ";
	for (int i = 0; i <= n; ++i) {
		if (!(cin >> func[i])) {
			cout << "Invalid coefficient" << endl;
			return 1;
		}
	}

	Polynomial p(func);
	auto roots = p.findRoots();


	cout << "Roots: ";
	if (roots.empty())
		cout << "none";
	else {
		for (ld root : roots) {
			if (root == 0.0L) root = 0.0L;
			cout << fixed << setprecision(9) << root << ' ';
		}
	}

	cout << endl;
	return 0;
}
