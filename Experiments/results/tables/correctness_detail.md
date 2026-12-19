| function | instance | qubits | aux | Aer cases | Aer passed | all inputs | all passed |
|---|---|---|---|---|---|---|---|
| Adj | edge2 | 3 | 0 | 4 | 4 | 4 | 4 |
| Adj | fig1a_star3 | 5 | 0 | 16 | 16 | 16 | 16 |
| Adj | path4 | 5 | 0 | 16 | 16 | 16 | 16 |
| Adj | fig1c_two_stars_joined | 7 | 0 | 64 | 64 | 64 | 64 |
| Adj | fig1d_two_stars_isolated | 7 | 0 | 64 | 64 | 64 | 64 |
| Adj | random16 | 9 | 0 | 256 | 256 | 256 | 256 |
| Equal | 1-bit | 3 | 0 | 4 | 4 | 4 | 4 |
| Equal | 2-bit | 5 | 0 | 16 | 16 | 16 | 16 |
| Equal | 3-bit | 7 | 0 | 64 | 64 | 64 | 64 |
| Equal | 4-bit | 9 | 0 | 256 | 256 | 256 | 256 |
| Less | 1-bit | 3 | 0 | 4 | 4 | 4 | 4 |
| Less | 2-bit | 5 | 0 | 16 | 16 | 16 | 16 |
| Less | 3-bit | 7 | 0 | 64 | 64 | 64 | 64 |
| Less | 4-bit | 9 | 0 | 256 | 256 | 256 | 256 |
| Ordered | k=1, 2-bit | 3 | 0 | 4 | 4 | 4 | 4 |
| Ordered | k=2, 2-bit | 6 | 1 | 16 | 16 | 16 | 16 |
| Ordered | k=3, 2-bit | 9 | 2 | 64 | 64 | 64 | 64 |
| Ordered | k=4, 2-bit | 12 | 3 | 256 | 256 | 256 | 256 |
| Ordered | k=2, 4-bit | 10 | 1 | 256 | 256 | 256 | 256 |
| Ordered | k=3, 3-bit | 12 | 2 | 256 | 256 | 512 | 512 |
| Dominated | fig1a_star3, k=1 | 6 | 1 | 16 | 16 | 16 | 16 |
| Dominated | fig1a_star3, k=2 | 9 | 2 | 64 | 64 | 64 | 64 |
| Dominated | path4, k=2 | 9 | 2 | 64 | 64 | 64 | 64 |
| Dominated | cycle4, k=3 | 12 | 3 | 256 | 256 | 256 | 256 |
| Dominated | fig1c_two_stars_joined, k=2 | 12 | 2 | 256 | 256 | 512 | 512 |
| Dominated | fig1d_two_stars_isolated, k=3 | 16 | 3 | 200 | 200 | 4096 | 4096 |
| Dominated | random16, k=2 | 15 | 2 | 200 | 200 | 4096 | 4096 |
| AllDominated | fig1a_star3, k=1 | 10 | 7 | 4 | 4 | 4 | 4 |
| AllDominated | fig1a_star3, k=2 | 13 | 8 | 16 | 16 | 16 | 16 |
| AllDominated | fig1a_star3, k=3 | 16 | 9 | 64 | 64 | 64 | 64 |
| AllDominated | path4, k=2 | 13 | 8 | 16 | 16 | 16 | 16 |
| AllDominated | cycle4, k=2 | 13 | 8 | 16 | 16 | 16 | 16 |
| AllDominated | fig1c_two_stars_joined, k=2 | 20 | 13 | 64 | 64 | 64 | 64 |
| AllDominated | fig1d_two_stars_isolated, k=3 | 24 | 14 | 96 | 96 | 512 | 512 |
| AllDominated | random16, k=2 | 31 | 22 | 12 | 12 | 256 | 256 |
| Verifier | fig1a_star3, k=1 | 11 | 8 | 4 | 4 | 4 | 4 |
| Verifier | fig1b_path3_isolated, k=2 | 14 | 9 | 16 | 16 | 16 | 16 |
| Verifier | path4, k=2 | 14 | 9 | 16 | 16 | 16 | 16 |
| Verifier | path4, k=3 | 17 | 10 | 64 | 64 | 64 | 64 |
| Verifier | fig1c_two_stars_joined, k=2 | 21 | 14 | 64 | 64 | 64 | 64 |
| Verifier | star7, k=2 | 21 | 14 | 64 | 64 | 64 | 64 |
| Verifier | fig1d_two_stars_isolated, k=3 | 25 | 15 | 128 | 128 | 512 | 512 |
| Verifier | random16, k=2 | 32 | 23 | 12 | 12 | 256 | 256 |
| VerifierHint | fig1a_star3, k=1 | 12 | 9 | 4 | 4 | 4 | 4 |
| VerifierHint | fig1b_path3_isolated, k=2 | 15 | 10 | 16 | 16 | 16 | 16 |
| VerifierHint | fig1c_two_stars_joined, k=2 | 22 | 15 | 64 | 64 | 64 | 64 |
| VerifierHint | fig1d_two_stars_isolated, k=3 | 26 | 16 | 48 | 48 | 512 | 512 |
| VerifierHint | random16, k=2 | 33 | 24 | 8 | 8 | 256 | 256 |
