#include <iostream>
#include <vector>
#include <sstream>
#include <algorithm>
#include <chrono>
#include <deque>
#include <queue>
#include <cstdint>

#include <fstream>
#include <filesystem>
#include <string>
#include <cstdlib>


using namespace std;
using namespace std::chrono;
namespace fs = std::filesystem;


class Graph {
public:
    int V;
    vector<vector<int>> adj;

    explicit Graph(int V) : V(V) {
        this->V = V;
        adj.resize(V);
    }

    void addEdge(int u, int v) {
        if (find(adj[u].begin(), adj[u].end(), v) == adj[u].end()) {
            adj[u].push_back(v);
        }
        if (find(adj[v].begin(), adj[v].end(), u) == adj[v].end()) {
            adj[v].push_back(u);
        }
    }

    // Return the common degree (assuming the graph is regular).
    int degree() const {
        if (V == 0) return 0;
        return static_cast<int>(adj[0].size());
    }

    // Check if the graph is regular (all vertices have the same degree).
    bool isRegular() const {
        if (V == 0) return true;
        int d = static_cast<int>(adj[0].size());
        for (int i = 1; i < V; ++i) {
            if (static_cast<int>(adj[i].size()) != d) {
                return false;
            }
        }
        return true;
    }

    void inputGraph() {
        // Reads an adjacency list from standard input.
        // Each of the next V lines corresponds to one vertex i (0-based index)
        // and contains all its neighbours separated by spaces.
        //
        // Example for a 3-regular graph on 4 vertices:
        // 1 2 3
        // 0 2 3
        // 0 1 3
        // 0 1 2
        for (int i = 0; i < V; ++i) {
            string line;
            // Skip empty lines if any
            do {
                if (!getline(cin, line)) {
                    break;
                }
            } while (line.empty());

            if (line.empty()) continue;

            stringstream ss(line);
            int neighbor;
            while (ss >> neighbor) {
                addEdge(i, neighbor);
            }
        }
    }
};

// Global best cycle storage
static vector<int> bestCycle;
static int maxCycleLen = 0;
static bool foundMaxBound = false;
static bool deadFront = false;   // set by applyForcedAdditions

// Pruning switches (all on by default); used for the ablation study.
static bool optResidual  = true;   // residual bound (Lemma "Residual bound")
static bool optForced    = true;   // forced front extensions
static bool optDeadFront = true;   // dead-front rule (requires optForced)
static bool optCutoff    = true;   // global cutoff by the upper bound U(n,d)

// Global banned mask to avoid duplicate cycle searches (used in cubic version)
static uint64_t bannedMask = 0ULL;

// Helper functions to work with bit masks (for cubic-specific algorithm)
inline bool isSet(uint64_t mask, int v) {
    return (mask & (1ULL << v)) != 0ULL;
}
inline void setBit(uint64_t &mask, int v) {
    mask |= (1ULL << v);
}
inline void clearBit(uint64_t &mask, int v) {
    mask &= ~(1ULL << v);
}

// Portable popcount for 64-bit masks
inline int popcount64(uint64_t x) {
#if defined(__GNUG__) || defined(__clang__)
    return __builtin_popcountll(x);
#else
    int count = 0;
    while (x != 0) {
        x &= x - 1;
        ++count;
    }
    return count;
#endif
}

void printIgnoredMask(uint64_t mask, int V, const std::string& label = "ignored") {
    cout << "[" << label << "] ";
    bool first = true;
    for (int v = 0; v < V; ++v) {
        if (mask & (1ULL << v)) {
            if (!first) cout << ", ";
            cout << v;
            first = false;
        }
    }
    if (first) cout << "(empty)";
    cout << "\n";
}

// Forward declaration of the cubic-specific DFS
void dfsInducedCycleMaskGeneral(const Graph &g, int current, int parent,
                         deque<int> &path,
                         uint64_t visitedMask, uint64_t ignoredMask,
                         int cutoff);

// This function applies forced back-additions and returns true when cycle is detected.
bool applyForcedAdditions(const Graph &g,
                          deque<int> &path,
                          uint64_t &visitedMask,
                          uint64_t &ignoredMask)
{
    bool changed = true;
    while (changed) {
        changed = false;

        /// DEBUG
//        cout << "[applyForcedAdditions] Current path: ";
//        for (auto v : path) cout << v << " ";
//        cout << "\n";

        if (path.empty()) return false;

        int frontV = path.front();
        int secondFromFront = -1;
        if (path.size() >= 2) {
            secondFromFront = path[1];
        }

        // Check forced additions at the front of the path.
        {
            int neighborsWithNewVertex = 0;
            int candidate = -1;

            for (int nb : g.adj[frontV]) {
                if (nb == secondFromFront) continue; // Do not go back immediately.

                if (isSet(visitedMask, nb)) {
                    // Already visited neighbour.
                    if (nb == path.back() && path.size() >= 3) {
                        // cycle found
                        int cycleLen = static_cast<int>(path.size());
                        if (cycleLen > maxCycleLen) {
                            maxCycleLen = cycleLen;
                            bestCycle.assign(path.begin(), path.end());
                        }
                        /// DEBUG
//                        cout << "[applyForcedAdditions] CFound cycle: ";
//                        for (auto v : path) cout << v << " ";
//                        cout << "\n";
                        return true;
                    } else {
                        // chord -> path cannot be extended in an induced way
                        /// DEBUG:
                        //cout << "[applyForcedAdditions] Potential chord/cycle at front between " << frontV << " and " << nb << endl;
                        ignoredMask |= (1ULL << frontV);
                        return false;
                    }
                } else if (!isSet(ignoredMask, nb) && !isSet(bannedMask, nb)) {
                    neighborsWithNewVertex++;
                    candidate = nb;
                }
            }

            if (neighborsWithNewVertex == 0) {
                ignoredMask |= (1ULL << frontV);
                deadFront = true;   // dead front: no cycle can extend this path
                return false;
            }

            if (neighborsWithNewVertex > 1) {
                // No forced addition.
            } else if (neighborsWithNewVertex == 1) {
                // Forced extension at the front.
                int forced = candidate;
                path.push_front(forced);

                /// DEBUG:
                //cout << "[applyForcedAdditions] Forcing neighbor " << forced << " in front of path\n";

                setBit(visitedMask, forced);
                changed = true;
                continue;
            }
        }
    }
    return false;
}

// Closure check without forced extensions (used with --no-forced):
// if the two ends of the path are adjacent, record the cycle and return true.
bool closesCycle(const Graph &g, const deque<int> &path) {
    if (path.size() < 3) return false;
    int front = path.front(), back = path.back();
    for (int nb : g.adj[front]) {
        if (nb == back) {
            int cycleLen = static_cast<int>(path.size());
            if (cycleLen > maxCycleLen) {
                maxCycleLen = cycleLen;
                bestCycle.assign(path.begin(), path.end());
            }
            return true;
        }
    }
    return false;
}

// The helper ignores one neighbour while adding other one to front and back of the path for the first vertex.
void firstExtension(const Graph &g,
                    int a, int b,   // neighbors to add
                    int start,
                    deque<int> &path,
                    uint64_t visitedMask,
                    uint64_t ignoredMask,
                    int cutoff)
{

    path.push_back(a);
    setBit(visitedMask, a);
    path.push_front(b);
    setBit(visitedMask, b);

    for(int nb : g.adj[start]) {
        if (nb != a && nb != b) setBit(ignoredMask, nb);
    }

    /// DEBUG
//    cout << "[firstExtension] Current path: ";
//    for (auto v : path) cout << v << " ";
//    cout << "\n";

    int current = path.back();
    int parent = start;
    dfsInducedCycleMaskGeneral(g, current, parent, path, visitedMask, ignoredMask, cutoff);
}

// DFS for induced cycles in a general d-regular graph.
// Path can be extended at the back in this function;
// forced additions may extend at the front via applyForcedAdditions.
void dfsInducedCycleMaskGeneral(const Graph &g, int current, int parent,
                                deque<int> &path,
                                uint64_t visitedMask, uint64_t ignoredMask,
                                int cutoff)
{
    // Dynamic pruning: if even adding all remaining non-banned vertices
    // cannot exceed current best, backtrack.
    if (optResidual) {
        int remainingVertices = g.V - popcount64(visitedMask | bannedMask | ignoredMask);
        if (static_cast<int>(path.size()) + remainingVertices <= maxCycleLen) {
            return;
        }
    }

    // If the path is too short, we haven't "chosen a direction" yet.
    // We systematically try all unordered pairs of neighbours of the start vertex.
    if (path.size() < 3) {
        if (path.empty()) return;

        int startV = path.front();
        const auto &nbrs = g.adj[startV];
        int deg = static_cast<int>(nbrs.size());

        // For each unordered pair (a, b) of neighbours of startV,
        // we start a new branch via firstExtension.
        for (int i = 0; i < deg; ++i) {
            for (int j = i + 1; j < deg; ++j) {
                int a = nbrs[i];
                int b = nbrs[j];

                // Optionally respect bannedMask for neighbours as well:
                // if either neighbour is globally banned, skip this pair.
                if (isSet(bannedMask, a) || isSet(bannedMask, b)) {
                    continue;
                }

                // Local copies so that each pair exploration starts from
                // the same initial path and masks.
                uint64_t locVisited = visitedMask;
                uint64_t locIgnored = ignoredMask;
                deque<int> localPath = path; // currently [startV]

                firstExtension(g, a, b, startV,
                               localPath, locVisited, locIgnored, cutoff);

                if (foundMaxBound) return;
            }
        }

        // After exploring all pairs from this start, nothing more to do in this call.
        return;
    }
    else {
        // ForceFront (once per call, as in Algorithm 2): closure test,
        // dead front, and forced extensions at the front of the path.
        const int front0 = path.front();
        deadFront = false;
        bool closed = optForced
            ? applyForcedAdditions(g, path, visitedMask, ignoredMask)
            : closesCycle(g, path);   // without forcing, still detect closure
        auto undoFront = [&]() {
            while (path.front() != front0) {
                clearBit(visitedMask, path.front());
                path.pop_front();
            }
        };
        if (closed) {
            // ends adjacent: the only induced cycle containing the path (Lemma "Closure")
            if (maxCycleLen >= cutoff) foundMaxBound = true;
            undoFront();
            return;
        }
        if (optDeadFront && deadFront) {
            // dead front: no induced cycle can contain this path
            undoFront();
            return;
        }
        const int front = path.front();   // front after forced extensions

        // Try extending the path from 'current' (the back)
        for (int nb : g.adj[current]) {
            // Don't go directly back to parent
            if (nb == parent) continue;

//            cout << "[dfsInducedCycleMask] current: " << current << " looking at nb: " << nb << endl;
//            cout << "[dfsInducedCycleMask] current ignored list: ";
//            printIgnoredMask(ignoredMask,g.V);

            // Respect global banned vertices and local ignored vertices
            if (isSet(bannedMask, nb) || isSet(ignoredMask, nb)) {
                //cout << "[dfsInducedCycleMask] nb is banned or ignored" << endl;
                continue;
            }

            // Cycle closure: edge from current to current start (path.front()).
            if (nb == path.front() && path.size() >= 3) {
                int cycleLen = static_cast<int>(path.size());
                if (cycleLen > maxCycleLen) {
                    maxCycleLen = cycleLen;
                    bestCycle.assign(path.begin(), path.end());
                    /// DEBUG:
//                    cout << "[dfsInducedCycleMask] Found longest cycle yet: ";
//                    for (auto v: path) cout << v << " ";
//                    cout << "\n";
                }
                if (maxCycleLen >= cutoff) {
                    foundMaxBound = true;
                }
                undoFront();
                return;
            }

            // Never revisit vertices already on the path
            if (isSet(visitedMask, nb)) {
                continue;
            }

            // nb must see exactly ONE visited vertex (the current endpoint)
            int neighboursInVisited = 0;
            for (int w: g.adj[nb]) {
                if (isSet(visitedMask, w) && w != path.front()) {
                    neighboursInVisited++;
                }
            }
            /// DEBUG:
//            cout << "[dfsInducedCycleMask] current=" << current
//                 << ", path.size()=" << path.size()
//                 << ", neighbors count= " << neighboursInVisited << "\n";

            if (neighboursInVisited != 1) {
                // This vertex would break the induced property (chord or disconnected),
                // so remember it in ignoredMask and never try it again from this branch.
                setBit(ignoredMask, nb);
                /// DEBUG:
                //cout << "[dfsInducedCycleMask] adding " << nb << " to ignored" << endl;
                continue;
            }

            // Safe to extend the path with nb
            path.push_back(nb);
            setBit(visitedMask, nb);

            /// DEBUG:
//            cout << "[dfsInducedCycleMask] adding " << nb << " to path" << endl;
//            printIgnoredMask(ignoredMask,g.V);

            // Add other neighbours to ignore
            vector<int> ignoredNbrs;
            for (int n : g.adj[current]) {
//                cout << "[dfsInducedCycleMask] looking at neighbour " << n << " of current " << current << ", deciding if ignore" << endl;
                if (n != nb && !isSet(ignoredMask, n) && !isSet( visitedMask, n)) {
                    setBit(ignoredMask, n);
                    ignoredNbrs.push_back(n);
//                    cout << "[dfsInducedCycleMask] adding " << n << " to ignore (other neighbour)" << endl;
                }
            }

            {
                int newCurrent = path.back();
                int newParent = path[path.size() - 2];
                dfsInducedCycleMaskGeneral(g, newCurrent, newParent,
                                           path, visitedMask, ignoredMask, cutoff);
            }

            if (foundMaxBound) return;

            // Backtrack: remove vertices the child added at the front, then nb
            while (path.front() != front) {
                /// DEBUG:
//                cout << "[dfsInducedCycleMask]  removing " << path.front() << " from path" << endl;
                clearBit(visitedMask, path.front());
                path.pop_front();
            }
            int removed = path.back();
            path.pop_back();
            clearBit(visitedMask, removed);
            for (int n : ignoredNbrs) {
                clearBit(ignoredMask, n);
            }

            /// DEBUG:
//            cout << "[dfsInducedCycleMask]  did not found max bound, current path: ";
//            for (auto v : path) cout << v << " ";
//            cout << "; removing " << removed << " and from ignore: "; for (auto v : ignoredNbrs) cout << v << ", " << endl;
            ignoredNbrs.clear();
        }
        undoFront();
    }
}

// Checks that 'cyc' is an induced cycle of g (consecutive vertices adjacent,
// no other edges among its vertices). Used for witness validation.
bool isInducedCycle(const Graph &g, const vector<int> &cyc) {
    int k = static_cast<int>(cyc.size());
    if (k < 3) return false;
    uint64_t m = 0ULL;
    for (int v : cyc) { if (isSet(m, v)) return false; setBit(m, v); }
    for (int i = 0; i < k; ++i) {
        int v = cyc[i], prev = cyc[(i + k - 1) % k], next = cyc[(i + 1) % k];
        int inside = 0; bool seenPrev = false, seenNext = false;
        for (int w : g.adj[v]) if (isSet(m, w)) {
            ++inside; if (w == prev) seenPrev = true; if (w == next) seenNext = true;
        }
        if (inside != 2 || !seenPrev || !seenNext) return false;
    }
    return true;
}

int inducedCycleUpperBound(int n, int d) {
    if (d <= 1) return 0;          // no cycles in 0/1-regular (except trivial stuff)
    // formula: floor( d / (2(d-1)) * n )
    return (d * n) / (2 * (d - 1));
}

// Public wrapper for the general algorithm.
vector<int> findInducedCycleMaskGeneral(Graph &g, int d)
{
    bestCycle.clear();
    maxCycleLen = 0;
    foundMaxBound = false;

    /// NOTE: For reading multiple graphs from file
    bannedMask = 0ULL;

    int initialCutoff = optCutoff ? inducedCycleUpperBound(g.V, d) : g.V;
//    cout << "Upper limit is: " << initialCutoff << endl;

    for (int start = 0; start < g.V; ++start) {
        if (foundMaxBound) break;

        if (g.V - start <= maxCycleLen) {
            /// DEBUG:
//            cout << "[findInducedCycleMask] Breaking early at vertex " << start << " (remaining vertices too few).\n";
            break;
        }

        uint64_t visitedMask = 0ULL;
        uint64_t ignoredMask = 0ULL;

        setBit(visitedMask, start);
        deque<int> path;
        path.push_back(start);

        /// DEBUG:
//        cout << "\n[findInducedCycleMask] Starting new DFS from vertex "
//             << start << "...\n";

        dfsInducedCycleMaskGeneral(g, start, -1, path,
                            visitedMask, ignoredMask, initialCutoff);

        if (maxCycleLen == initialCutoff) {
            foundMaxBound = true;
        }

        setBit(bannedMask, start);
    }

    return bestCycle;
}

// =====================================================================
//  Graph descriptors (used in data set mode)
// =====================================================================

static std::vector<std::vector<bool>> buildAdjMatrix(const Graph &g) {
    std::vector<std::vector<bool>> mat(g.V, std::vector<bool>(g.V, false));
    for (int u = 0; u < g.V; ++u)
        for (int v : g.adj[u]) { mat[u][v] = true; mat[v][u] = true; }
    return mat;
}

// Number of triangles.
static int countTriangles(const Graph &g) {
    auto mat = buildAdjMatrix(g);
    int tri = 0;
    for (int i = 0; i < g.V; ++i)
        for (int j = i + 1; j < g.V; ++j) if (mat[i][j])
            for (int k = j + 1; k < g.V; ++k)
                if (mat[i][k] && mat[j][k]) ++tri;
    return tri;
}

// Number of induced (chordless) 4-cycles.
static int countInducedC4(const Graph &g) {
    auto mat = buildAdjMatrix(g);
    long long cnt = 0;
    int V = g.V;
    for (int a = 0; a < V; ++a) for (int b = 0; b < V; ++b) if (b != a && mat[a][b])
    for (int c = 0; c < V; ++c) if (c != a && c != b && mat[b][c] && !mat[a][c])
    for (int d = 0; d < V; ++d) if (d != a && d != b && d != c && mat[c][d] && mat[d][a] && !mat[b][d])
        ++cnt;
    return static_cast<int>(cnt / 8);   // 4 rotations x 2 directions
}

// Diameter and average distance (BFS from every vertex).
static void computeDistances(const Graph &g, int &diameter, double &avgDist) {
    const int INF = 1e9;
    diameter = 0; long long sum = 0, pairs = 0;
    for (int s = 0; s < g.V; ++s) {
        std::vector<int> dist(g.V, INF);
        std::queue<int> q; dist[s] = 0; q.push(s);
        while (!q.empty()) {
            int u = q.front(); q.pop();
            for (int v : g.adj[u]) if (dist[v] == INF) { dist[v] = dist[u] + 1; q.push(v); }
        }
        for (int t = 0; t < g.V; ++t) if (t != s && dist[t] < INF) {
            sum += dist[t]; ++pairs; diameter = std::max(diameter, dist[t]);
        }
    }
    avgDist = pairs ? static_cast<double>(sum) / pairs : 0.0;
}

// =====================================================================
//  Input
// =====================================================================

// Reads "n" followed by n adjacency lines.
static bool readAdjacency(std::istream &in, Graph &g) {
    int n;
    if (!(in >> n)) return false;
    std::string line; std::getline(in, line);   // rest of first line
    g = Graph(n);
    for (int i = 0; i < n; ++i) {
        do { if (!std::getline(in, line)) return false; } while (line.empty());
        std::stringstream ss(line); int nb;
        while (ss >> nb) {
            if (nb < 0 || nb >= n) return false;
            g.addEdge(i, nb);
        }
    }
    return true;
}

// Expects a file stem like "4_20_tests".
static bool parseRegVFromStem(const std::string &stem, int &reg, int &V) {
    size_t p1 = stem.find('_');
    if (p1 == std::string::npos) return false;
    size_t p2 = stem.find('_', p1 + 1);
    try {
        reg = std::stoi(stem.substr(0, p1));
        V = std::stoi(stem.substr(p1 + 1, p2 == std::string::npos ? std::string::npos : p2 - p1 - 1));
        return true;
    } catch (...) { return false; }
}

static int parseIntAfterColon(const std::string &line) {
    size_t pos = line.find(':');
    if (pos == std::string::npos) return -1;
    try { return std::stoi(line.substr(pos + 1)); } catch (...) { return -1; }
}

struct AscGraph {
    std::string header;
    int minEdgeCut = -1, girth = -1;
    Graph g{0};
};

// Reads the next graph of a genreg-derived .asc file.
// Format per graph: "Graph k:", "Min Edge Cut: x", "Girth: y", n, n adjacency lines.
static bool readNextAsc(std::istream &in, AscGraph &out) {
    std::string line;
    do { if (!std::getline(in, line)) return false; } while (line.rfind("Graph", 0) != 0);
    out.header = line;
    std::string cutLine, girthLine;
    if (!std::getline(in, cutLine) || !std::getline(in, girthLine)) return false;
    out.minEdgeCut = parseIntAfterColon(cutLine);
    out.girth = parseIntAfterColon(girthLine);
    return readAdjacency(in, out.g);
}

// =====================================================================
//  Solving
// =====================================================================

struct Result { std::vector<int> cycle; double ms; };

static Result solve(Graph &g) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<int> best = findInducedCycleMaskGeneral(g, g.degree());
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count() / 1000.0;
    if (!best.empty() && !isInducedCycle(g, best)) {
        std::cerr << "ERROR: returned cycle is not an induced cycle\n";
        std::exit(2);
    }
    return {best, ms};
}

// Returns an error message, or "" if the graph can be processed.
static std::string checkGraph(const Graph &g) {
    if (g.V > 64) return "more than 64 vertices";
    if (optCutoff && !g.isRegular()) return "not regular (use --no-cutoff for non-regular graphs)";
    return "";
}

// =====================================================================
//  Modes
// =====================================================================

static int runSingle(const std::string &file) {
    Graph g(0);
    bool ok;
    if (file.empty()) ok = readAdjacency(std::cin, g);
    else { std::ifstream in(file); if (!in) { std::cerr << "Cannot open " << file << "\n"; return 1; }
           ok = readAdjacency(in, g); }
    if (!ok) { std::cerr << "Error: malformed input\n"; return 1; }
    std::string err = checkGraph(g);
    if (!err.empty()) { std::cerr << "Error: graph is " << err << "\n"; return 1; }

    Result r = solve(g);
    std::cout << "Detected regular degree d = " << g.degree() << "\n";
    std::cout << "Execution time: " << r.ms << " ms\n";
    if (r.cycle.empty()) { std::cout << "No induced cycle found.\n"; return 0; }
    std::cout << "Longest Induced Cycle (length " << r.cycle.size() << "): ";
    for (int v : r.cycle) std::cout << v << " ";
    std::cout << "\n";
    return 0;
}

static int runBatch(const fs::path &inPath, fs::path outDir) {
    std::ifstream in(inPath);
    if (!in) { std::cerr << "Cannot open " << inPath << "\n"; return 1; }
    std::string stem = inPath.stem().string();
    int reg = 0, Vname = 0;
    parseRegVFromStem(stem, reg, Vname);
    if (outDir.empty())
        outDir = inPath.parent_path() / "test_results" / (std::to_string(reg) + "_regular")
                 / (std::to_string(Vname) + "_vertices");
    fs::create_directories(outDir);
    fs::path outPath = outDir / (stem + "_summary.txt");
    std::ofstream out(outPath);
    if (!out) { std::cerr << "Cannot create " << outPath << "\n"; return 1; }

    out << "Input file: " << inPath.string() << "\n\n";
    AscGraph a; int count = 0, skipped = 0;
    while (readNextAsc(in, a)) {
        ++count;
        out << a.header << "\nMin Edge Cut: " << a.minEdgeCut << "\nGirth: " << a.girth
            << "\nVertices: " << a.g.V << "\n";
        std::string err = checkGraph(a.g);
        if (!err.empty()) { out << "SKIPPED: " << err << "\n\n"; ++skipped; continue; }
        Result r = solve(a.g);
        out << "Algorithm time: " << r.ms << " ms\n"
            << "Longest induced cycle length = " << r.cycle.size() << "\nCycle: ";
        for (int v : r.cycle) out << v << " ";
        out << "\n\n";
    }
    out << "Processed graphs: " << count << " (skipped " << skipped << ")\n";
    std::cout << "Processed " << count << " graphs, wrote " << outPath.string() << "\n";
    return 0;
}

static int runDataset(const fs::path &inDir, fs::path outCsv) {
    if (!fs::is_directory(inDir)) { std::cerr << "Not a directory: " << inDir << "\n"; return 1; }
    if (outCsv.empty()) outCsv = inDir / "results" / "dataset.csv";
    if (outCsv.has_parent_path()) fs::create_directories(outCsv.parent_path());
    std::ofstream csv(outCsv);
    if (!csv) { std::cerr << "Cannot create " << outCsv << "\n"; return 1; }
    csv << "input_file,stem,regularity,vertices,graph_index,min_edge_cut,girth,"
           "algo_time_ms,longest_cycle_len,triangles,c4_induced,diameter,avg_distance\n";

    std::vector<fs::path> files;
    for (const auto &e : fs::directory_iterator(inDir))
        if (e.is_regular_file() && e.path().extension() == ".asc") files.push_back(e.path());
    std::sort(files.begin(), files.end());   // deterministic order

    long long total = 0;
    for (const auto &p : files) {
        std::ifstream in(p);
        std::string stem = p.stem().string();
        int reg = 0, Vname = 0;
        if (!parseRegVFromStem(stem, reg, Vname)) { std::cerr << "Skipping " << p << " (bad name)\n"; continue; }
        AscGraph a; int idx = 0;
        while (readNextAsc(in, a)) {
            ++idx;
            std::string err = checkGraph(a.g);
            if (!err.empty()) {
                std::cerr << "  skipping graph " << idx << " of " << p.filename().string()
                          << ": " << err << "\n";
                continue;
            }
            int tri = countTriangles(a.g), c4 = countInducedC4(a.g), diam = 0; double avg = 0;
            computeDistances(a.g, diam, avg);
            Result r = solve(a.g);   // timing excludes the descriptors
            csv << p.filename().string() << "," << stem << "," << a.g.degree() << "," << a.g.V << ","
                << idx << "," << a.minEdgeCut << "," << a.girth << "," << r.ms << ","
                << r.cycle.size() << "," << tri << "," << c4 << "," << diam << "," << avg << "\n";
            ++total;
        }
        std::cout << "  " << p.filename().string() << ": " << idx << " graphs\n";
    }
    std::cout << "Processed " << total << " graphs from " << files.size()
              << " files, wrote " << outCsv.string() << "\n";
    return 0;
}

static void usage() {
    std::cout <<
"Usage: lic [options] [FILE]            solve one graph (adjacency format, FILE or stdin)\n"
"       lic [options] --batch FILE.asc  solve all graphs of a .asc file, write a summary\n"
"       lic [options] --dataset DIR     solve all .asc files in DIR, write one CSV\n"
"\n"
"Options:\n"
"  -o, --output PATH   output directory (--batch) or CSV file (--dataset)\n"
"  --no-residual       disable the residual bound\n"
"  --no-forced         disable forced front extensions (also disables dead front)\n"
"  --no-deadfront      disable the dead-front rule\n"
"  --no-cutoff         disable the upper-bound cutoff (allows non-regular graphs)\n"
"  -h, --help          show this help\n";
}

int main(int argc, char **argv) {
    std::string mode = "single", target, output;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto needArg = [&](const std::string &opt) -> std::string {
            if (i + 1 >= argc) { std::cerr << opt << " needs an argument\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "-h" || a == "--help") { usage(); return 0; }
        else if (a == "--batch")   { mode = "batch";   target = needArg(a); }
        else if (a == "--dataset") { mode = "dataset"; target = needArg(a); }
        else if (a == "-o" || a == "--output") output = needArg(a);
        else if (a == "--no-residual")  optResidual = false;
        else if (a == "--no-forced")    { optForced = false; optDeadFront = false; }
        else if (a == "--no-deadfront") optDeadFront = false;
        else if (a == "--no-cutoff")    optCutoff = false;
        else if (!a.empty() && a[0] == '-') { std::cerr << "Unknown option " << a << "\n"; usage(); return 1; }
        else target = a;
    }
    if (mode == "batch")   return runBatch(target, output);
    if (mode == "dataset") return runDataset(target, output);
    return runSingle(target);
}