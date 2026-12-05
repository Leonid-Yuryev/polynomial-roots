# Polynomial Real Root Finder

A C++ program that finds the real roots of a polynomial using derivatives and bisection.

## Background

I am a first-year student. In a math class, we studied a theorem about finding a root of a function on an interval. I decided to apply it to cubic functions and used the derivative to determine the intervals. Then I added a search for the outermost bounds. After writing the program for cubic functions, I discovered that my algorithm could also find the roots of polynomials of degree n, and I rewrote the program accordingly. The code was initially recursive, and I rewrote it as a loop because recursion depth is limited.

## How it works

1. Build a chain of derivatives until a linear function remains.
2. Find the root of the linear function.
3. The roots of the derivative split the axis into intervals where the previous polynomial is monotonic.
4. Search for the outer bounds with steps that double each time.
5. On each interval that contains a root, refine it by bisection.
6. Repeat steps 3–5 until the original polynomial is reached.

## Build and run

```bash
g++ -std=c++17 -O2 main.cpp -o roots
./roots
```

Example for x³ − 6x² + 11x − 6: enter the degree `3`, then the coefficients `1 -6 11 -6`. The roots are approximately 1, 2 and 3.

## Example output

```
Enter degree: 3
Enter 4 coefficients: 1 -6 11 -6
Roots: 0.999999997 2.000000000 3.000000003
```

## Usage in code

```cpp
#include "polynomial.hpp"

Polynomial p({1, -6, 11, -6});
auto roots = p.findRoots();
```

## Limitations

- The roots are approximate; the error can exceed `1e-9`.
- A multiple root is listed only once.
- Very close roots (closer than `1e-7`) are merged.
- For high degrees or ill-conditioned coefficients, roots may be missed or false roots may appear.
- For very large roots, the bisection loop may never terminate.
