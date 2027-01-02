# Part IV: verification of the numerical values

| Where | Quantity | Printed | Computed | Verdict |
|---|---|---|---|---|
| Sec. 6 | C = B^2, C symmetric |  | SymPy, exact | OK |
| Sec. 6 | eigenvalues of C are phi^2 and phi^{-2} |  | SymPy: [3/2 - sqrt(5)/2, sqrt(5)/2 + 3/2] | OK |
| Sec. 6 | phi^2 | 2.6180... | 2.61803398874989 | OK |
| Sec. 6 and Table 2 | phi^{-2} | 0.3819... | 0.381966011250105 | OK |
| Table 2 | hyperbolicity constant lambda_0 = phi^{-2} | 0.3819\ldots | 0.381966011250105 | OK |
| Table 2 | Lipschitz constant L = phi^2 | 2.6180\ldots | 2.61803398874989 | OK |
| Prop. 6.1(b) | r_0 = rho_0/(2L) = 1/(10 phi^2) |  | convention r_0 = rho_0/(2L) of Sec. 2.1 | OK |
| Prop. 6.1(b) | alpha_* = rho_0/2 = 1/10 and delta_* = r_0/2 = 1/(20 phi^2) |  | mpmath | OK |
| Prop. 6.1(b) | beta_* = min{delta_*/sqrt2, 3 alpha_*/(1-lambda)} = delta_*/sqrt2 for every lambda in (phi^{-2}, 1) |  | 3 alpha_*/(1-lambda) >= 0.3 > delta_*/sqrt2 = 0.0135045 | OK |
| Prop. 6.1(b) | beta_* = 1/(20 sqrt2 phi^2) | 0.01350... | 0.0135045378368863 | OK |
| Table 2 | expansiveness constant beta_* | 0.01350\ldots | 0.0135045378368863 | OK |
| Prop. 6.1(b), proof | 2 rho_0 = 2/5 < 1/2 (injectivity radius of the flat torus) |  | exact | OK |
| Prop. 6.2 | (1 - lambda') beta_*/12 = (1 - lambda')/(240 sqrt2 phi^2) |  | mpmath | OK |
| Sec. 6 and Prop. 6.2 | 1/(480 sqrt2 phi^2) | 5.62\ldots\cdot10^{-4} | 0.00056268907653693 | OK |
| Table 2 | stability threshold (480 sqrt2 phi^2)^{-1} | 5.62\ldots\times10^{-4} | 0.00056268907653693 | OK |
| Prop. 6.2 | for lambda' = 1/2 and eps <= 1/(480 sqrt2 phi^2): 3 eps < lambda' - phi^{-2} |  | 3 eps = 0.001688 < 0.118 | OK |
| Prop. 6.2 | 3 eps/(1 - lambda') = 6 eps for lambda' = 1/2 |  | exact | OK |
| Sec. 6 and Prop. 6.2 | gamma = log2/(2 log phi) | 0.7202... | 0.720210045206278 | OK |
| Table 2 | Hoelder exponent log2/(2 log phi) | 0.7202\ldots | 0.720210045206278 | OK |
| Prop. 3.3, eq. (29), for f_C | gamma = log(1/lambda')/log L with L = phi^2 lies in (0,1) for lambda' in (phi^{-2}, 1) |  | mpmath | OK |
| Sec. 6.3 | A_C derived from A for the words 00, 01, 10 equals [[1,1,1],[1,1,0],[1,1,1]] |  | words ['00', '01', '10'] | OK |
| Sec. 6.3 | eigenvalues of A_C are phi^2, phi^{-2}, 0 |  | SymPy: [3/2 - sqrt(5)/2, sqrt(5)/2 + 3/2, 0] | OK |
| Sec. 6.3 | mixing time of A_C is 2 (A_C has a zero entry, A_C^2 > 0) |  | [[3, 3, 2], [2, 2, 1], [3, 3, 2]] | OK |
| Sec. 6.3 | phi^{-2} A_C^T has eigenvalues 1, phi^{-4}, 0 |  | SymPy, exact | OK |
| Sec. 6.3 | phi^{-4} | 0.1458... | 0.145898033750315 | OK |
| Table 2 | second eigenvalue phi^{-4} | 0.1458\ldots | 0.145898033750315 | OK |
| Sec. 6.3 | coding bound sqrt2 a phi^{-2N}: a = phi (phi^2+1)^{-1/2} (Part III, Prop. 10.2(d) with 2N) |  | SymPy | OK |
| Prop. 6.3(a) | h_top(f_C) = 2 log phi | 0.9624... | 0.962423650119207 | OK |
| Table 2 | topological entropy 2 log phi | 0.9624\ldots | 0.962423650119207 | OK |
| Prop. 6.3(c) | (1 + phi^2)^{-1} | 0.2763... | 0.276393202250021 | OK |
| Prop. 6.3(c) | vol(B_n(x,eps))/exp(S_n phi^u) lies in [2 phi^2 eps^2, 4 phi^2 eps^2] (adaptive quadrature of the area of K_n) |  | eps=0.01, n=1: 3.14159 phi^2 eps^2; eps=0.01, n=8: 4.0 phi^2 eps^2; eps=0.1, n=1: 3.14159 phi^2 eps^2; eps=0.1, n=8: 4.0 phi^2 eps^2; eps=0.27, n=1: 3.14159 phi^2 eps^2; eps=0.27, n=8: 4.0 phi^2 eps^2 | OK (the ratio tends to pi phi^2 eps^2 at n = 1 and to 4 phi^2 eps^2 (times a factor < 1) as n grows) |
| Prop. 6.3(c), proof | /l/ <= (phi^2 + 1) eps < 1 exactly when eps < (1 + phi^2)^{-1}; //C// = phi^2 |  | definition | OK |
| Sec. 6.4 (after Prop. 6.3) | C_eps = max{4 phi^2 eps^2, (2 phi^2 eps^2)^{-1}} gives C_eps^{-1} <= ratio <= C_eps |  | follows from (c): 1/C_eps <= 2 phi^2 eps^2 and 4 phi^2 eps^2 <= C_eps | OK |
| Prop. 6.4(a) | N_n = /det(C^n - I)/ = phi^{2n} + phi^{-2n} - 2 = L_{2n} - 2 and tr(A_C^n) = L_{2n}, n = 1..40 |  | exact integers (Lucas numbers L_{2n}) | OK |
| Prop. 6.4(b), proof | tr(A_C^n) - (N_n - 1) = 3 preimages of 0, n = 1..40 |  | exact | OK |
| Prop. 6.4(b), proof | /det(B - I)/ = 1 and /det(B^2 - I)/ = /det(C - I)/ = 1 |  | exact | OK |
| Prop. 6.4(a) | brute-force count of the solutions of (C^n - I)x in Z^2 on the grid (1/d)Z^2 / Z^2, n = 1..8 |  | n=1: 1, n=2: 5, n=3: 16, n=4: 45, n=5: 121, n=6: 320, n=7: 841, n=8: 2205 | OK (every solution lies on this grid because (C^n - I)^{-1} has denominator d) |
| Prop. 6.4(c) | e^{-n h} N_n - 1 = -2 e^{-n h} + e^{-2n h} and e^{-n h} tr(A_C^n) - 1 = e^{-2n h} |  | SymPy, symbolic n | OK |
| Figure 6 data | two curves of 12 points each, at n = 1, ..., 12 |  | 12 and 12 points | OK |
| Figure 6 data | n = 1: 2 phi^{-2n} - phi^{-4n} | 6.1803e-01 | 0.618033988749895 | OK |
| Figure 6 data | n = 1: phi^{-4n} | 1.4590e-01 | 0.145898033750315 | OK |
| Figure 6 data | n = 2: 2 phi^{-2n} - phi^{-4n} | 2.7051e-01 | 0.270509831248423 | OK |
| Figure 6 data | n = 2: phi^{-4n} | 2.1286e-02 | 0.0212862362522082 | OK |
| Figure 6 data | n = 3: 2 phi^{-2n} - phi^{-4n} | 1.0835e-01 | 0.108350559986541 | OK |
| Figure 6 data | n = 3: phi^{-4n} | 3.1056e-03 | 0.00310562001514186 | OK |
| Figure 6 data | n = 4: 2 phi^{-2n} - phi^{-4n} | 4.2119e-02 | 0.0421193686506316 | OK |
| Figure 6 data | n = 4: phi^{-4n} | 4.5310e-04 | 0.000453103853784822 | OK |
| Figure 6 data | n = 5: 2 phi^{-2n} - phi^{-4n} | 1.6195e-02 | 0.0161951305502148 | OK |
| Figure 6 data | n = 5: phi^{-4n} | 6.6107e-05 | 6.6106961351896e-5 | OK |
| Figure 6 data | n = 6: 2 phi^{-2n} - phi^{-4n} | 6.2016e-03 | 0.00620159515460527 | OK |
| Figure 6 data | n = 6: phi^{-4n} | 9.6449e-06 | 9.64487567844972e-6 | OK |
| Figure 6 data | n = 7: 2 phi^{-2n} - phi^{-4n} | 2.3711e-03 | 0.0023710754108872 | OK |
| Figure 6 data | n = 7: phi^{-4n} | 1.4072e-06 | 1.40716839725205e-6 | OK |
| Figure 6 data | n = 8: 2 phi^{-2n} - phi^{-4n} | 9.0600e-04 | 0.000906002404467329 | OK |
| Figure 6 data | n = 8: phi^{-4n} | 2.0530e-07 | 2.05303102314657e-7 | OK |
| Figure 6 data | n = 9: 2 phi^{-2n} - phi^{-4n} | 3.4611e-04 | 0.000346110590105528 | OK |
| Figure 6 data | n = 9: phi^{-4n} | 2.9953e-08 | 2.99533189505484e-8 | OK |
| Figure 6 data | n = 10: 2 phi^{-2n} - phi^{-4n} | 1.3221e-04 | 0.000132209552573453 | OK |
| Figure 6 data | n = 10: phi^{-4n} | 4.3701e-09 | 4.37013033918107e-9 | OK |
| Figure 6 data | n = 11: 2 phi^{-2n} - phi^{-4n} | 5.0501e-05 | 5.05005870934734e-5 | OK |
| Figure 6 data | n = 11: phi^{-4n} | 6.3759e-10 | 6.37593423719117e-10 | OK |
| Figure 6 data | n = 12: 2 phi^{-2n} - phi^{-4n} | 1.9290e-05 | 1.92896583332726e-5 | OK |
| Figure 6 data | n = 12: phi^{-4n} | 9.3024e-11 | 9.30236268527509e-11 | OK |
| Remark 4.20(4) | log(1/rho_bar) < 3.1e-4 for theta^{1/2} > phi^{-1} (standard aperture; value at theta^{1/2} = phi^{-1} is the supremum) |  | interval [0.000303031, 0.000303031]; both factors log(1/kappa) and log(1/theta^{1/2}) decrease in theta^{1/2} | OK |
| Remark 4.20(4) | log(1/rho_bar) < 0.018 with the small aperture of Part I, Remark 5.8 |  | interval [0.0172694, 0.0172694] | OK |
| Remark 4.20(4) | monotonicity on a grid of 400 values of theta^{1/2} in (phi^{-1}, 1) |  | max 0.00030303 and 0.017269 | OK |
| Remark 4.20(4) | rho_bar_0 = theta^{c} (not kappa^{1/(2M)}) because theta^{1/2} > 1/N = 1/3 |  | exact | OK |
| Remark 4.20(4) | exact rate delta_partial = h_top(f_C) = 2 log phi | 0.962... | 0.962423650119207 | OK |
| Figure 5 | K_n is the intersection of the disc (k = 0) with the ellipse k = n - 1 (convexity in k) |  | 20000 random points for each n = 2..6 | OK |
| Figure 5 | phi^{-2} (half width of the ellipse of K_2) | 0.381966 | 0.381966011250105 | OK |
| Figure 5 | half width phi^{-2}/sqrt2 of the inner rectangle | 0.270091 | 0.270090756737726 | OK |
| Figure 5 | half height 1/sqrt2 of the inner rectangle | 0.707107 | 0.707106781186548 | OK |
| Figure 8 | n = 1: normalized volume of the Bowen ball | 3.141593 | 3.14159265358979 | OK |
| Figure 8 | n = 2: normalized volume of the Bowen ball | 3.820904 | 3.82090361306599 | OK |
| Figure 8 | n = 3: normalized volume of the Bowen ball | 3.971975 | 3.97197541307401 | OK |
| Figure 8 | n = 4: normalized volume of the Bowen ball | 3.995867 | 3.99586687213874 | OK |
| Figure 8 | n = 5: normalized volume of the Bowen ball | 3.999396 | 3.99939602571763 | OK |
| Figure 8 | n = 6: normalized volume of the Bowen ball | 3.999912 | 3.9999118608808 | OK |
| Figure 8 | n = 7: normalized volume of the Bowen ball | 3.999987 | 3.99998714024018 | OK |
| Figure 8 | n = 8: normalized volume of the Bowen ball | 3.999998 | 3.99999812377705 | OK |
| Figure 8 | n = 9: normalized volume of the Bowen ball | 4.000000 | 3.99999972626256 | OK |
| Figure 8 | n = 10: normalized volume of the Bowen ball | 4.000000 | 3.99999996006224 | OK |
| Sec. 6.6 and Figure 8 | the ratio equals pi for n = 1, increases with n, lies between 4/(1 + phi^{-4(n-1)}) and 4, and tends to 4 |  | 3.141593, 3.820904, 3.971975, 3.995867, 3.999396, 3.999912, 3.999987, 3.999998, 4.0, 4.0 | OK |
| Figure 8 | phi^{-4} in the dashed curve 4/(1 + phi^{-4(n-1)}) | 0.1458980338 | 0.145898033750315 | OK |
| Sec. 6.5 | the corners (+-eps phi^{-2(n-1)} c_n, +-eps c_n) lie on the circle and on the ellipse; the rectangle has the area 4 eps^2 phi^{-2(n-1)} c_n^2 |  | SymPy for n = 1..6; the lower bound of Figure 8 is this area times phi^{2(n-1)} | OK |
| Figure 9 | D_3(0,rho) = {/s/ <= rho, /u/ <= rho/4} has area rho^2 = omega_1^2 rho^2 e^{S_2 phi^u} (omega_1 = 2, phi^u = -log 2); its images stay in /v/ <= rho, the second with u-width 2 rho |  | SymPy | OK |
| Figure 10 | the 2^n strips have width (6/5)3^{-n}, are disjoint, have total area (36/25)(2/3)^n, and are drawn to scale for n = 1, 2, 3 |  | exact arithmetic; 14 of 14 strips found in the picture | OK |
| Sec. 7.4 | phi^u = -log 3, h_top = log 2 and P(phi^u) = log 2 - log 3 = log(2/3) |  | SymPy | OK |

88 checks: 88 OK, 0 to look at.
