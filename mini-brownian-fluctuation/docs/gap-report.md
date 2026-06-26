# Gap Report — mini-brownian-fluctuation

## Current Gaps (minor)
1. **L9: Active Brownian particles** — No simulation of self-propelled particles
2. **L9: Quantum Brownian motion** — Only Nyquist quantum correction; no full Caldeira-Leggett model
3. **L9: Time crystals in driven Brownian systems** — Not implemented

## Priority: Low
All L1-L8 are fully covered. The L9 gaps are research-level topics that
may be addressed in future versions. Current implementation provides a
solid foundation for extension.

## Coverage Statistics
- Total implemented functions: 120+
- C source files: 8 (3443 lines include/ + src/)
- Lean 4 theorems: 8
- Test assertions: 44 tests, all passing
- Examples: 4 end-to-end examples
