// Simulator for the Barabasi-Albert model and two variants
//
//   BA: growth + preferential attachment
//   RandomAttachment: growth + random (uniform) attachment
//   NoGrowth: no growth + preferential attachment
//
// Output (written to ../data/, run from the code/ folder):
//   <Variant>_degree_sequence.txt     one degree per line, at t_max (input for the R scripts)
//   <Variant>_timeseries_<label>.txt  two columns "t k": degree of a tracked vertex over time
//
// Usage:  ./simulate <BA|RandomAttachment|NoGrowth> [n0 m0 tmax seed]
//
// Conventions from lab 6 guide:
// - vertices 0 .. n0-1 exist at t = 0 (initial graph)
// - with growth, the vertex arriving at time t (t >= 1) has id n0 + t - 1
// - degree of a vertex = number of its stubs in the stub vector
// - no multiedges and no self-loops

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;

struct Params {
    string variant;
    int n_vertices; // initial number of vertices
    int e_add; // edges added per time step
    int tmax; // number of time steps
    uint64_t seed;
};

// State of the network. Not every variant needs every field:
//   stubs     -> preferential attachment (BA, NoGrowth)
//   adjacency -> needed to forbid multiedges in NoGrowth (in the growth variants the
//                new vertex has no neighbours yet, so it is enough to avoid picking
//                the same target twice within one step)
struct Network {
    vector<int> degree;                    // degree[v]
    vector<int> stubs;                     // each edge (u,v) pushes u and v
    vector<unordered_set<int>> adjacency;  // neighbours of each vertex
};

// Vertices whose degree we record at every time step
struct Tracker {
    vector<int> vertex;        // vertex id
    vector<int> start_time;    // first time step at which the vertex exists
    vector<string> label;      // used in the output file name
    vector<vector<pair<int, int>>> series;  // (t, k) pairs

    void add(int v, int t0, const string& lab) {
        vertex.push_back(v);
        start_time.push_back(t0);
        label.push_back(lab);
        series.emplace_back();
    }

    void record(int t, const Network& net) {
        for (size_t i = 0; i < vertex.size(); ++i) {
            if (t >= start_time[i]) series[i].push_back({t, net.degree[vertex[i]]});
        }
    }
};

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

// Adds an undirected edge u - v, updating degree, stubs and adjacency
void add_edge(Network& net, int u, int v) {
    net.degree[u]++;
    net.degree[v]++;
    net.stubs.push_back(u);
    net.stubs.push_back(v);
    net.adjacency[u].insert(v);
    net.adjacency[v].insert(u);
}

// Adds a new isolated vertex and returns its id
int add_vertex(Network& net) {
    net.degree.push_back(0);
    net.adjacency.emplace_back();
    return (int)net.degree.size() - 1;
}

// Builds the network at t = 0: n0 vertices plus the initial edges
void build_initial_graph(Network& net, const Params& p) {
    if (p.e_add > p.n_vertices) {
        cerr << "Initial graph has n0=" << p.n_vertices << " vertices, but m0=" << p.e_add
             << " edges are added per step: m0 must be <= n0\n";
        exit(1);
    }

    for (int i = 0; i < p.n_vertices; ++i) add_vertex(net);

    if (p.variant == "BA" || p.variant == "RandomAttachment") {
        for (int u = 0; u < p.n_vertices; ++u)
            for (int v = u + 1; v < p.n_vertices; ++v)
                add_edge(net, u, v);
    } else if (p.variant == "NoGrowth") {
        for (int u = 0; u < p.n_vertices; ++u)
            add_edge(net, u, (u + 1) % p.n_vertices);
    }

    if (net.stubs.empty()) {
        cerr << "Initial graph has no edges (n0 = " << p.n_vertices << ")\n";
        exit(1);
    }
}

// Picks n_targets DISTINCT targets with probability proportional to degree,
// excluding `self` and current neighbours of `self`.
vector<int> preferential_targets(const Network& net, int self, int n_targets, mt19937_64& random_generator) {
    vector<int> targets;
    uniform_int_distribution<size_t> pick(0, net.stubs.size() - 1);
    while ((int)targets.size() < n_targets) {
        int candidate = net.stubs[pick(random_generator)];
        if (candidate != self &&
            find(targets.begin(), targets.end(), candidate) == targets.end() &&
            !net.adjacency[self].count(candidate)) {
            targets.push_back(candidate);
        }
    }
    return targets;
}

// Picks n_targets DISTINCT targets uniformly among the vertices 0 .. n_existing-1
vector<int> random_targets(int n_existing, int n_targets, mt19937_64& random_generator) {
    if (n_targets > n_existing) {
        cerr << "Cannot pick " << n_targets << " distinct targets among n_existing=" << n_existing
             << " vertices\n";
        exit(1);
    }
    vector<int> targets;
    uniform_int_distribution<int> pick(0, n_existing - 1);
    while ((int)targets.size() < n_targets) {
        int candidate = pick(random_generator);
        if (find(targets.begin(), targets.end(), candidate) == targets.end()) {
            targets.push_back(candidate);
        }
    }
    return targets;
}

// ---------------------------------------------------------------------------
// The three variants. Each one runs t = 1 .. tmax and calls tracker.record(t, net)
// at the end of every step.
// ---------------------------------------------------------------------------

void simulate_ba(Network& net, Tracker& tracker, const Params& p, mt19937_64& random_generator) {
    for (int t = 1; t <= p.tmax; ++t) {
        int v = add_vertex(net);
        auto targets = preferential_targets(net, v, p.e_add, random_generator);
        for (int target : targets) add_edge(net, v, target);
        tracker.record(t, net);
    }
}

void simulate_random_attachment(Network& net, Tracker& tracker, const Params& p, mt19937_64& random_generator) {
    for (int t = 1; t <= p.tmax; ++t) {
        int v = add_vertex(net);
        auto targets = random_targets(p.n_vertices + t - 1, p.e_add, random_generator);
        for (int target : targets) add_edge(net, v, target);
        tracker.record(t, net);
    }
}

void simulate_no_growth(Network& net, Tracker& tracker, const Params& p, mt19937_64& random_generator) {
    // uniform choice of the vertex that receives the new edges
    uniform_int_distribution<int> pick(0, p.n_vertices - 1);
    for (int t = 1; t <= p.tmax; ++t) {
        int u = pick(random_generator);
        auto targets = preferential_targets(net, u, p.e_add, random_generator);
        for (int target : targets) add_edge(net, u, target);
        tracker.record(t, net);
    }
}

// ---------------------------------------------------------------------------
// Output
// ---------------------------------------------------------------------------

void write_degree_sequence(const string& path, const Network& net) {
    ofstream out(path);
    for (int k : net.degree) out << k << "\n";
}

void write_time_series(const string& path, const vector<pair<int, int>>& series) {
    ofstream out(path);
    out << "t k\n";
    for (auto& [t, k] : series) out << t << " " << k << "\n";
}

// ---------------------------------------------------------------------------

int main(int argc, char** argv) {
    if (argc < 2) {
        cerr << "Usage: " << argv[0] << " <BA|RandomAttachment|NoGrowth> [n0 m0 tmax seed]\n";
        return 1;
    }

    Params p;
    p.variant = argv[1];
    // Defaults (change here or pass on the command line); report the values used
    bool no_growth = (p.variant == "NoGrowth");
    p.n_vertices   = no_growth ? 1000 : 5;
    p.e_add = 4;
    p.tmax = no_growth ? 10000 : 100000;
    p.seed = 12345;
    if (argc >= 6) {
        p.n_vertices = stoi(argv[2]);
        p.e_add = stoi(argv[3]);
        p.tmax = stoi(argv[4]);
        p.seed = stoull(argv[5]);
    }

    if (p.variant != "BA" && p.variant != "RandomAttachment" && !no_growth) {
        cerr << "Unknown variant: " << p.variant << "\n";
        return 1;
    }

    mt19937_64 random_generator(p.seed);
    Network net;
    build_initial_graph(net, p);
    size_t initial_edges = net.stubs.size() / 2;

    // Vertices to track. Growth: vertices arriving at t = 1, 10, 100, 1000 (never t = 0).
    // NoGrowth: everyone exists at t = 0, so track four fixed vertex ids instead
    // (ids go from 0 to n0-1, so 1000 becomes 999 when n0 = 1000).
    Tracker tracker;
    for (int arrival_time : {1, 10, 100, 1000}) {
        if (no_growth) {
            int id = min(arrival_time, p.n_vertices - 1);
            tracker.add(id, 1, "v" + to_string(id));
        } else {
            tracker.add(p.n_vertices + arrival_time - 1, arrival_time, "t" + to_string(arrival_time));
        }
    }

    if (p.variant == "BA") simulate_ba(net, tracker, p, random_generator);
    else if (p.variant == "RandomAttachment") simulate_random_attachment(net, tracker, p, random_generator);
    else simulate_no_growth(net, tracker, p, random_generator);

    // Sanity checks: catch unfinished TODOs before writing garbage files
    // (every step adds exactly e_add edges in all three variants)
    size_t expected_n = no_growth ? p.n_vertices : (size_t)p.n_vertices + p.tmax;
    size_t expected_edges = initial_edges + (size_t)p.e_add * p.tmax;
    if (net.degree.size() != expected_n || net.stubs.size() / 2 != expected_edges) {
        cerr << "Network has " << net.degree.size() << " vertices (expected " << expected_n
             << ") and " << net.stubs.size() / 2 << " edges (expected " << expected_edges
             << "): are the TODOs implemented?\n";
        return 1;
    }

    string base = "../data/" + p.variant;
    write_degree_sequence(base + "_degree_sequence.txt", net);
    for (size_t i = 0; i < tracker.vertex.size(); ++i)
        write_time_series(base + "_timeseries_" + tracker.label[i] + ".txt", tracker.series[i]);

    cout << p.variant << ": n0=" << p.n_vertices << " m0=" << p.e_add << " tmax=" << p.tmax
         << " seed=" << p.seed << " -> " << net.degree.size() << " vertices, "
         << net.stubs.size() / 2 << " edges\n";
    return 0;
}
