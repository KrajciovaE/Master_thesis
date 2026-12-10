# LIC Manual

LIC searches for a longest induced (chordless) cycle in a graph. The executable is built from `lic.cpp` and supports single-graph, batch, and dataset modes.

## Build

Use a C++17 compiler. From the project directory, either build with MinGW-w64/GCC:

```powershell
g++ -std=c++17 -O2 lic.cpp -o lic.exe
```

Or with the Microsoft C++ compiler (run from a Visual Studio Developer PowerShell or Developer Command Prompt):

```powershell
cl /std:c++17 /O2 /EHsc lic.cpp /Fe:lic.exe
```

## Single Graph

The input is an adjacency list. The first line is the number of vertices `n`; the following `n` non-empty lines list the neighbors of vertices `0` through `n-1`. Separate neighbor indices with spaces. Indices are zero-based, and every index must be in `[0, n-1]`. Edges are treated as undirected, so listing an edge at either endpoint is sufficient.

Example: a 5-cycle, saved as `n12_d4_test.txt`:

```text
12
1 2 3 4 
0 2 3 4 
0 1 3 4 
0 1 2 5 
0 1 2 5 
3 4 6 7 
5 8 9 10 
5 8 9 11 
6 7 10 11 
6 7 10 11 
6 8 9 11 
7 8 9 10 

```

Run it from PowerShell:

```powershell
.\lic.exe n12_d4_test.txt
```

If no filename is provided, LIC reads the graph from standard input:

```powershell
Get-Content n12_d4_test.txt | .\lic.exe
```

The program reports the detected degree, execution time, and a longest induced cycle. If there is no cycle, it reports that no induced cycle was found.

## Batch Mode

Batch mode reads all graphs in one genreg-derived `.asc` file and writes a text summary:

```powershell
.\lic.exe --batch .\graphs\4_14_tests.asc
```

Each graph in the file must have this structure:

```text
Graph 1:
Min Edge Cut: 4
Girth: 3
6
1 2 3 4 
0 2 3 5 
0 1 4 5 
0 1 4 5 
0 2 3 5 
1 2 3 4 
```

The structure repeats for subsequent graphs. By default, the summary is written to a `test_results` directory beside the input file, under folders named for the regular degree and vertex count. Use `-o` to select a different output directory:

```powershell
.\lic.exe --batch .\graphs\4_14_tests.asc -o .\results
```

## Dataset Mode

Dataset mode processes every `.asc` file directly inside a directory and writes a CSV containing cycle results and graph descriptors (triangles, induced 4-cycles, diameter, and average distance):

```powershell
.\lic.exe --dataset .\graphs
```

By default, the CSV is written to `graphs\results\dataset.csv`. Use `-o` to choose a CSV path:

```powershell
.\lic.exe --dataset .\graphs -o .\results\dataset.csv
```

For dataset mode, each `.asc` filename must begin with the regular degree and vertex count separated by underscores, for example `3_20_tests.asc`. Files with an unrecognized name are skipped.

## Options

Options can be used with any mode:

- `--no-residual` disables residual-bound pruning.
- `--no-forced` disables forced front extensions and also disables the dead-front rule.
- `--no-deadfront` disables only the dead-front rule.
- `--no-cutoff` disables the regular-graph upper-bound cutoff and allows non-regular graphs.
- `-o PATH`, `--output PATH` sets the batch output directory or dataset CSV path.
- `-h`, `--help` prints the command-line usage.

## Input Limits and Notes

- Graphs with more than 64 vertices are not processed; the search uses 64-bit vertex masks.
- By default, the graph must be regular. Use `--no-cutoff` to process a non-regular graph.
- In single-graph mode, the input filename is optional. In batch and dataset modes, use the corresponding `--batch` or `--dataset` option.
