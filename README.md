

## 📌 Problem Statement
We are given:
- `n`: number of roots provided.
- `k`: minimum number of roots required to solve (degree of polynomial = `k - 1`).
- Each root: `{ "base": B, "value": "..." }`.

The goal:  
Find the polynomial of degree `k - 1` that agrees with the given points.

---

## ⚙️ Implementation
- Language: **C++17**  
- Libraries: 
  - [nlohmann/json](https://github.com/nlohmann/json) (`json.hpp`) for parsing JSON
  - [Boost.Multiprecision](https://www.boost.org/doc/libs/) for big integer support  
- Algorithm:
  - Decode each `value` into decimal using its `base`.
  - Treat JSON key as the x-coordinate.
  - Use **Lagrange interpolation** to build a degree `k - 1` polynomial from subsets of points.
  - Select the polynomial that fits the maximum number of points.

---

## 🛠️ Build Instructions
Make sure Boost is installed (via Homebrew on macOS):

```bash
brew install boost
