# Circuit Retiming Tool

A Python program that finds the smallest clock period a synchronous circuit can reach by moving its existing registers, using the Leiserson-Saxe retiming algorithm.

## Results

| Circuit | Clock period before | Clock period after |
|---|---|---|
| IIR filter (`example_input.txt`) | 3 | 2 |
| 4-node ring (`circuit2.txt`) | 4 | 2 |
| 5 nodes, two loops (`circuit3.txt`) | 6 | 4 |

## How it works

1. Read the circuit as a graph: nodes have delays, and edges have register counts.
2. Compute the W matrix (fewest registers) and D matrix (longest delay) for each pair of nodes.
3. For a candidate clock period, write the timing limits as inequalities.
4. Solve them with Bellman-Ford, which also detects periods that are impossible.
5. Binary search for the smallest period that works, then write the retimed circuit.

## How to run

It needs Python 3 and no extra packages.

```
python retime.py examples/example_input.txt output.txt
```

This writes the retimed circuit to `output.txt` and every step of the algorithm to `output_log.txt`.

## Input format

```
TotalNodes=4
NodeDelays=1,1,2,2
Edge13=1
MaxClockCycle=3
```

- `Edge13=1` is an edge from node 1 to node 3 with 1 register. With 10 or more nodes, write `Edge1_12=0`.
- `MaxClockCycle` is optional.
- Lines starting with `//` are comments.

## Credits

Course project for ECE 527 (High Performance Digital Systems), Portland State University, Fall 2026, by Thanusha Pappula and one project partner.
We used an AI tool to help write the code.
