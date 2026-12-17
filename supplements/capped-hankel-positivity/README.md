# The first nonzero jet of every true finite-cap Hankel minor

For the unrestricted abstract nearest-neighbor process at every
fixed positive total rate and directional split, each fixed
ordered Hankel minor is strictly positive for sufficiently small
cap time. Its leading degree and exact coefficient follow from
the endpoint Green kernel. The proof tracks where additional
recoveries first enter a connected arrow cluster, so the conclusion
applies to true extinction probabilities, not just no-birth paths.

The necessary small-time threshold can depend on the minor,
the rate and the split. There is no universal small-time interval
for all minors asserted, and no stationary or eventual-time claim.

    g++ -O3 -std=c++17 -Wall -Wextra generator.cpp -o gen -lgmpxx -lgmp
    sha256sum -c SHA256SUMS
    python3 -B audit.py | diff -u checks.txt -
