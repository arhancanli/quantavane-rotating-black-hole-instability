# Programs
The proofs of the paper do not use a computer. These programs check formulas. Python 3; `check_known.py` needs mpmath, `values_products.py` needs numpy.

| program | what it does | arithmetic |
|---|---|---|
| `check_reduction.py` | inserts series solutions of the ordinary differential equations of Section 2 with random data into all components of the Einstein-Maxwell equations, D = 5, 7, 9, 11 | exact, modulo two primes |
| `check_reduction.py control` | the same with one coefficient changed: components must be wrong | exact |
| `check_products.py` | the same for the vacuum equations of Section 6, horizons S^p x S^q with (p,q) = (3,2), (3,3), (5,2), (3,5), (5,3), (7,2) | exact, modulo two primes |
| `check_products.py control` | the same with one coefficient changed: components must be wrong | exact |
| `check_known.py` | inserts the known rotating vacuum holes with equal angular momenta and a cosmological constant of either sign, D = 5, 7, 9, 11 | 40 digits |
| `check_identities.py` | the identities in the proof of the proposition on the eigenvalues z_i in Section 6, with a control | exact rational |
| `values_products.py` | values of z_1 and z_2 for n = 4 to 10 and n = 12 | floating point, not a proof |

Every program prints one line that begins with RESULT and ends with exit code 1 if something is wrong. There is no program for Sections 3 to 5.
