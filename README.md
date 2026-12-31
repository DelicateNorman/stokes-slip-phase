# Pressure-driven flow between shifted sinusoidal slip patterns

Read [proof.md](proof.md) for normalization, analytical bounds and the finite computation. Reproduce [output.txt](output.txt) with standard Python 3.9 or later.

```sh
python3 -B check.py
python3 -B direct.py
```

The default checks certify four wall speeds in one channel outside both sufficient regimes. The integers in parentheses enclose the wall speed in units of 1e-8. The comparison routine uses full internal precision.

To test a proposed counterexample use the argument order

```text
python3 -B check.py h b epsilon N cos1 sin1 cos2 sin2
```

Use rational inputs such as 1/2 and 4/5, with integer Fourier cutoff N. The last four numbers describe two points on the upper unit semicircle ordered by increasing phase. The checker verifies normalization and ordering. It requires the lower bound for the first speed to be larger than the upper bound for the second. Only a successful certificate proves a reversal. For example, the following false claim must be rejected.

```sh
python3 -B check.py 1/2 1 4/5 48 1 0 -1 0
```

The finite truncation error may require many orders for modulation near one. Fixed interval precision can also cause an inconclusive rejection. The optional direct.py comparison uses ordinary floating-point arithmetic and independent iteration of the Fourier equations. It has no role in validating a counterexample.
