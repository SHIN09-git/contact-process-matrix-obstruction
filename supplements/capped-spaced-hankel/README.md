# A positive spaced Hankel sequence for every finite jump range

When longer jumps are present, consecutive short-time Hankel
minors can be negative. Nevertheless, for every finite-range
profile there is a specific arithmetic subsequence of interval
lengths with strictly positive leading Hankel minors of every
finite order. The leading coefficients depend only on the
largest jump and its total rate. In particular every fixed such
profile has true finite-time infinite Hankel rank outside at most
countably many times.

This is a fixed-order short-time statement (no uniform interval
for all orders) with an analyticity consequence, not a sign
claim about the full matrix at other times or an eventual claim.

    g++ -O3 -std=c++17 -Wall -Wextra generator.cpp -o gen -lgmpxx -lgmp
    sha256sum -c SHA256SUMS
    python3 -B audit.py | diff -u checks.txt -
