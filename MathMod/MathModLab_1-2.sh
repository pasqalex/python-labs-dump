#!/usr/bin/env bash

N=${1:-100}

awk -v n="$N" '
function K(x, t)  {
	 return sin(t) * (t + x) 
}
function f(x)     { 
	return 2 - PI
}
function exact(x) {
	return x 
}

function abs(v)   {
	return v < 0 ? -v : v
}

BEGIN {
    	PI = 3.14159265 	#bruh
    	a = 0; b = PI / 2
    	h = (b - a) / (n - 1)
    	gz[1] = 0;                  gw[1] = 0.5688888888888889
    	gz[2] = -0.5384693101056831; gw[2] = 0.4786286704993665
    	gz[3] =  0.5384693101056831; gw[3] = 0.4786286704993665
    	gz[4] = -0.9061798459386640; gw[4] = 0.2369268850561891
    	gz[5] =  0.9061798459386640; gw[5] = 0.2369268850561891

    for (i = 1; i <= n; i++) X[i] = a + (i - 1) * h
    for (i = 1; i <= n; i++) {
        for (j = 1; j <= n; j++) M[i, j] = (i == j ? 1 : 0)
        R[i] = f(X[i])
        for (s = 1; s < n; s++) {				#кусок с форума
            xm = 0.5 * (X[s] + X[s + 1])
            for (q = 1; q <= 5; q++) {
                t  = xm + 0.5 * h * gz[q]
                kk = K(X[i], t) * 0.5 * h * gw[q]
                l  = (X[s + 1] - t) / h
                M[i, s]     -= kk * l
                M[i, s + 1] -= kk * (1 - l)
            }
        }
    }

#собсна Гаусс
    for (k = 1; k <= n; k++) {
        piv = k
        for (i = k + 1; i <= n; i++) if (abs(M[i, k]) > abs(M[piv, k])) piv = i
        if (piv != k) {
            for (j = k; j <= n; j++) { tmp = M[k, j]; M[k, j] = M[piv, j]; M[piv, j] = tmp }
            tmp = R[k]; R[k] = R[piv]; R[piv] = tmp
        }
        for (i = k + 1; i <= n; i++) {
            m = M[i, k] / M[k, k]
            for (j = k; j <= n; j++) M[i, j] -= m * M[k, j]
            R[i] -= m * R[k]
        }
    }
    for (i = n; i >= 1; i--) {
        s = R[i]
        for (j = i + 1; j <= n; j++) s -= M[i, j] * C[j]
        C[i] = s / M[i, i]
    }
    print  "аналитическое решение x"
    printf "%-12s %-16s %-16s %-10s\n", "x", "y_num", "y_exact", "погрешность"
    maxerr = 0
    for (p = 0; p <= 10; p++) {
        x = a + (b - a) * p / 10
        s = int((x - a) / h) + 1; if (s > n - 1) s = n - 1
        y = (C[s] * (X[s + 1] - x) + C[s + 1] * (x - X[s])) / h
        e = abs(y - exact(x)); if (e > maxerr) maxerr = e
        printf "%-12.6f %-16.10f %-16.10f %.2e\n", x, y, exact(x), e
    }
    printf "макимальная погрешность = %.3e\n", maxerr
}'
