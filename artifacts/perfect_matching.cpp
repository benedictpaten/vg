#include "perfect_matching.hpp"

#include <algorithm>
#include <limits>
#include <ranges>
#include <utility>

namespace vg {
namespace multipass {

using std::optional;
using std::vector;

namespace {

constexpr int NONE = -1;

/// The work of `cheapest_perfect_matching`. An edge's end is twice its number, and one more for its
/// second node. A blossom is an odd cycle of nodes and of other blossoms that is taken as one. A
/// top blossom, or a node in none, is outer or inner where the search has reached it from a node
/// that is not matched yet, by an even or an odd number of edges.
class Matcher {
public:
    Matcher(size_t nodes, const vector<MatchingEdge>& edges);

    /// Match all the nodes. Return whether that can be done.
    bool match();

    PerfectMatching result() const;

private:
    enum Label : char { FREE = 0, OUTER = 1, INNER = 2, SEEN = 5 };

    int node_at(int end) const {
        const MatchingEdge& edge = edges[end / 2];
        return (int)(end % 2 == 0 ? edge.a : edge.b);
    }

    /// What the edge costs above its nodes' prices, all doubled. It is right for edges between
    /// different top blossoms.
    int64_t slack(int edge) const {
        return 2 * edges[edge].cost - price[edges[edge].a] - price[edges[edge].b];
    }

    /// Call `visit` with each node of a blossom.
    template<typename Visit>
    void each_node(int blossom, const Visit& visit) const {
        if (blossom < nodes) {
            visit(blossom);
            return;
        }
        for (const int child : children[blossom]) {
            each_node(child, visit);
        }
    }

    /// Set the prices at first, and match what edges are at them.
    void start();

    /// Look for a way to match two more nodes, and do. Return whether there is one.
    bool match_two_more();

    /// Go on from the nodes that are in `queue`. Return whether two more are matched.
    bool search();

    /// Change the prices so that the search can go on. Return whether they can be.
    bool change_prices();

    void set_label(int node, Label how, int end);
    int common_outer(int v, int w);
    void make_blossom(int base_node, int edge);
    void open_blossom(int blossom, bool between);
    void turn_blossom(int blossom, int node);
    void turn_path(int edge);

    /// An index into a cycle, from its end where it is negative.
    static int around(const vector<int>& cycle, int at) {
        return cycle[at < 0 ? at + (int)cycle.size() : at];
    }

    const int nodes;
    const vector<MatchingEdge>& edges;
    /// The far ends of each node's edges.
    vector<vector<int>> ends;
    /// The far end of the edge that each node is matched by.
    vector<int> mate;
    vector<int64_t> price;
    // Of the nodes and the blossoms.
    vector<Label> label;
    /// The end, at the near side, of the edge that a label came by.
    vector<int> label_end;
    vector<int> best;
    vector<int> parent;
    vector<int> base;
    vector<vector<int>> children;
    /// The end by which each child is joined to the next.
    vector<vector<int>> child_ends;
    vector<vector<int>> best_edges;
    /// The top blossom of each node.
    vector<int> top;
    vector<int> unused;
    /// Whether an edge is known to be at its nodes' prices.
    vector<char> tight;
    vector<int> queue;
};

Matcher::Matcher(size_t n, const vector<MatchingEdge>& all)
    : nodes((int)n), edges(all), ends(n), mate(n, NONE), price(2 * n, 0), label(2 * n, FREE),
      label_end(2 * n, NONE), best(2 * n, NONE), parent(2 * n, NONE), base(2 * n, NONE),
      children(2 * n), child_ends(2 * n), best_edges(2 * n), top(n), tight(all.size(), 0) {
    for (int k = 0; k < (int)edges.size(); ++k) {
        ends[edges[k].a].push_back(2 * k + 1);
        ends[edges[k].b].push_back(2 * k);
    }
    for (int v = 0; v < nodes; ++v) {
        base[v] = v;
        top[v] = v;
    }
    for (int b = 2 * nodes - 1; b >= nodes; --b) {
        unused.push_back(b);
    }
}

void Matcher::start() {
    // Half of the cheapest edge each, and then as much more as there is. All prices are even, so
    // that the changes of them are whole numbers.
    for (int v = 0; v < nodes; ++v) {
        int64_t least = std::numeric_limits<int64_t>::max();
        for (const int end : ends[v]) {
            least = std::min(least, edges[end / 2].cost);
        }
        price[v] = ends[v].empty() ? 0 : least - (least % 2 != 0);
    }
    for (int v = 0; v < nodes; ++v) {
        int64_t least = std::numeric_limits<int64_t>::max();
        for (const int end : ends[v]) {
            least = std::min(least, slack(end / 2));
        }
        if (!ends[v].empty()) {
            price[v] += least;
        }
        for (const int end : ends[v]) {
            if (mate[v] == NONE && mate[node_at(end)] == NONE && slack(end / 2) == 0) {
                mate[v] = end;
                mate[node_at(end)] = end ^ 1;
            }
        }
    }
}

void Matcher::set_label(int node, Label how, int end) {
    const int b = top[node];
    label[node] = label[b] = how;
    label_end[node] = label_end[b] = end;
    best[node] = best[b] = NONE;
    if (how == OUTER) {
        each_node(b, [&](int v) { queue.push_back(v); });
    } else {
        const int out = mate[base[b]];
        set_label(node_at(out), OUTER, out ^ 1);
    }
}

int Matcher::common_outer(int v, int w) {
    // Go back from both in turn, to where one comes to what the other has seen.
    vector<int> seen;
    int found = NONE;
    while (v != NONE || w != NONE) {
        int b = top[v];
        if (label[b] == SEEN) {
            found = base[b];
            break;
        }
        seen.push_back(b);
        label[b] = SEEN;
        if (label_end[b] == NONE) {
            v = NONE;
        } else {
            v = node_at(label_end[b]);
            b = top[v];
            v = node_at(label_end[b]);
        }
        if (w != NONE) {
            std::swap(v, w);
        }
    }
    for (const int b : seen) {
        label[b] = OUTER;
    }
    return found;
}

void Matcher::make_blossom(int base_node, int edge) {
    int v = (int)edges[edge].a, w = (int)edges[edge].b;
    const int bb = top[base_node];
    int bv = top[v], bw = top[w];
    const int b = unused.back();
    unused.pop_back();
    base[b] = base_node;
    parent[b] = NONE;
    parent[bb] = b;
    vector<int>& path = children[b];
    vector<int>& path_ends = child_ends[b];
    path.clear();
    path_ends.clear();
    while (bv != bb) {
        parent[bv] = b;
        path.push_back(bv);
        path_ends.push_back(label_end[bv]);
        v = node_at(label_end[bv]);
        bv = top[v];
    }
    path.push_back(bb);
    std::ranges::reverse(path);
    std::ranges::reverse(path_ends);
    path_ends.push_back(2 * edge);
    while (bw != bb) {
        parent[bw] = b;
        path.push_back(bw);
        path_ends.push_back(label_end[bw] ^ 1);
        w = node_at(label_end[bw]);
        bw = top[w];
    }
    label[b] = OUTER;
    label_end[b] = label_end[bb];
    price[b] = 0;
    each_node(b, [&](int u) {
        if (label[top[u]] == INNER) {
            queue.push_back(u);
        }
        top[u] = b;
    });
    // The cheapest edge to each other outer blossom.
    vector<int> best_to(2 * nodes, NONE);
    auto offer = [&](int k) {
        int j = (int)edges[k].b;
        if (top[j] == b) {
            j = (int)edges[k].a;
        }
        const int bj = top[j];
        if (bj != b && label[bj] == OUTER && (best_to[bj] == NONE || slack(k) < slack(best_to[bj]))) {
            best_to[bj] = k;
        }
    };
    for (const int child : path) {
        if (child >= nodes && !best_edges[child].empty()) {
            std::ranges::for_each(best_edges[child], offer);
        } else {
            each_node(child, [&](int u) {
                for (const int end : ends[u]) {
                    offer(end / 2);
                }
            });
        }
        best_edges[child].clear();
        best[child] = NONE;
    }
    best_edges[b].clear();
    best[b] = NONE;
    for (const int k : best_to) {
        if (k != NONE) {
            best_edges[b].push_back(k);
            if (best[b] == NONE || slack(k) < slack(best[b])) {
                best[b] = k;
            }
        }
    }
}

void Matcher::open_blossom(int b, bool between) {
    for (const int child : children[b]) {
        parent[child] = NONE;
        if (child < nodes) {
            top[child] = child;
        } else if (between && price[child] == 0) {
            open_blossom(child, between);
        } else {
            each_node(child, [&](int v) { top[v] = child; });
        }
    }
    if (!between && label[b] == INNER) {
        // The children on the even way from where the search came in to the base stay in it.
        const vector<int> cycle = children[b];
        const vector<int> joins = child_ends[b];
        const int entry = top[node_at(label_end[b] ^ 1)];
        int j = (int)(std::ranges::find(cycle, entry) - cycle.begin());
        const int step = j % 2 != 0 ? 1 : -1;
        const int trick = j % 2 != 0 ? 0 : 1;
        if (j % 2 != 0) {
            j -= (int)cycle.size();
        }
        int p = label_end[b];
        while (j != 0) {
            label[node_at(p ^ 1)] = FREE;
            label[node_at(around(joins, j - trick) ^ trick ^ 1)] = FREE;
            set_label(node_at(p ^ 1), INNER, p);
            tight[around(joins, j - trick) / 2] = 1;
            j += step;
            p = around(joins, j - trick) ^ trick;
            tight[p / 2] = 1;
            j += step;
        }
        int child = around(cycle, j);
        label[node_at(p ^ 1)] = label[child] = INNER;
        label_end[node_at(p ^ 1)] = label_end[child] = p;
        best[child] = NONE;
        // Of the others, those that the search has reached by another edge are inner too.
        for (j += step; around(cycle, j) != entry; j += step) {
            child = around(cycle, j);
            if (label[child] == OUTER) {
                continue;
            }
            int reached = NONE;
            each_node(child, [&](int v) {
                if (reached == NONE && label[v] != FREE) {
                    reached = v;
                }
            });
            if (reached != NONE) {
                label[reached] = FREE;
                label[node_at(mate[base[child]])] = FREE;
                set_label(reached, INNER, label_end[reached]);
            }
        }
    }
    label[b] = FREE;
    label_end[b] = NONE;
    children[b].clear();
    child_ends[b].clear();
    base[b] = NONE;
    best_edges[b].clear();
    best[b] = NONE;
    unused.push_back(b);
}

void Matcher::turn_blossom(int b, int node) {
    // Match the blossom's nodes but `node`, which becomes its base.
    int t = node;
    while (parent[t] != b) {
        t = parent[t];
    }
    if (t >= nodes) {
        turn_blossom(t, node);
    }
    vector<int>& cycle = children[b];
    vector<int>& joins = child_ends[b];
    const int i = (int)(std::ranges::find(cycle, t) - cycle.begin());
    int j = i;
    const int step = i % 2 != 0 ? 1 : -1;
    const int trick = i % 2 != 0 ? 0 : 1;
    if (i % 2 != 0) {
        j -= (int)cycle.size();
    }
    while (j != 0) {
        j += step;
        t = around(cycle, j);
        const int p = around(joins, j - trick) ^ trick;
        if (t >= nodes) {
            turn_blossom(t, node_at(p));
        }
        j += step;
        t = around(cycle, j);
        if (t >= nodes) {
            turn_blossom(t, node_at(p ^ 1));
        }
        mate[node_at(p)] = p ^ 1;
        mate[node_at(p ^ 1)] = p;
    }
    std::rotate(cycle.begin(), cycle.begin() + i, cycle.end());
    std::rotate(joins.begin(), joins.begin() + i, joins.end());
    base[b] = base[cycle[0]];
}

void Matcher::turn_path(int edge) {
    for (const int far : {2 * edge + 1, 2 * edge}) {
        int p = far;
        int s = node_at(far ^ 1);
        while (true) {
            const int bs = top[s];
            if (bs >= nodes) {
                turn_blossom(bs, s);
            }
            mate[s] = p;
            if (label_end[bs] == NONE) {
                break;
            }
            const int bt = top[node_at(label_end[bs])];
            const int in = label_end[bt];
            s = node_at(in);
            const int j = node_at(in ^ 1);
            if (bt >= nodes) {
                turn_blossom(bt, j);
            }
            mate[j] = in;
            p = in ^ 1;
        }
    }
}

bool Matcher::search() {
    while (!queue.empty()) {
        const int v = queue.back();
        queue.pop_back();
        for (const int end : ends[v]) {
            const int k = end / 2;
            const int w = node_at(end);
            if (top[v] == top[w]) {
                continue;
            }
            const int64_t over = slack(k);
            if (over <= 0) {
                tight[k] = 1;
            }
            if (tight[k]) {
                if (label[top[w]] == FREE) {
                    set_label(w, INNER, end ^ 1);
                } else if (label[top[w]] == OUTER) {
                    const int found = common_outer(v, w);
                    if (found == NONE) {
                        turn_path(k);
                        return true;
                    }
                    make_blossom(found, k);
                } else if (label[w] == FREE) {
                    label[w] = INNER;
                    label_end[w] = end ^ 1;
                }
            } else if (label[top[w]] == OUTER) {
                const int b = top[v];
                if (best[b] == NONE || over < slack(best[b])) {
                    best[b] = k;
                }
            } else if (label[w] == FREE && (best[w] == NONE || over < slack(best[w]))) {
                best[w] = k;
            }
        }
    }
    return false;
}

bool Matcher::change_prices() {
    int64_t change = std::numeric_limits<int64_t>::max();
    int edge = NONE, inner = NONE;
    for (int v = 0; v < nodes; ++v) {
        if (label[top[v]] == FREE && best[v] != NONE && slack(best[v]) < change) {
            change = slack(best[v]);
            edge = best[v];
        }
    }
    for (int b = 0; b < 2 * nodes; ++b) {
        if (base[b] != NONE && parent[b] == NONE && label[b] == OUTER && best[b] != NONE
            && slack(best[b]) / 2 < change) {
            change = slack(best[b]) / 2;
            edge = best[b];
        }
    }
    for (int b = nodes; b < 2 * nodes; ++b) {
        if (base[b] != NONE && parent[b] == NONE && label[b] == INNER && price[b] < change) {
            change = price[b];
            inner = b;
        }
    }
    if (edge == NONE && inner == NONE) {
        return false;
    }
    for (int v = 0; v < nodes; ++v) {
        price[v] += label[top[v]] == OUTER ? change : label[top[v]] == INNER ? -change : 0;
    }
    for (int b = nodes; b < 2 * nodes; ++b) {
        if (base[b] != NONE && parent[b] == NONE) {
            price[b] += label[b] == OUTER ? change : label[b] == INNER ? -change : 0;
        }
    }
    if (inner != NONE) {
        open_blossom(inner, false);
    } else {
        tight[edge] = 1;
        const int a = (int)edges[edge].a;
        queue.push_back(label[top[a]] == OUTER ? a : (int)edges[edge].b);
    }
    return true;
}

bool Matcher::match_two_more() {
    std::ranges::fill(label, FREE);
    std::ranges::fill(best, NONE);
    std::ranges::fill(tight, 0);
    for (int b = nodes; b < 2 * nodes; ++b) {
        best_edges[b].clear();
    }
    queue.clear();
    for (int v = 0; v < nodes; ++v) {
        if (mate[v] == NONE && label[top[v]] == FREE) {
            set_label(v, OUTER, NONE);
        }
    }
    while (!search()) {
        if (!change_prices()) {
            return false;
        }
    }
    for (int b = nodes; b < 2 * nodes; ++b) {
        if (parent[b] == NONE && base[b] != NONE && label[b] == OUTER && price[b] == 0) {
            open_blossom(b, true);
        }
    }
    return true;
}

bool Matcher::match() {
    if (nodes % 2 != 0) {
        return false;
    }
    start();
    while (std::ranges::find(mate, NONE) != mate.end()) {
        if (!match_two_more()) {
            return false;
        }
    }
    return true;
}

PerfectMatching Matcher::result() const {
    PerfectMatching found;
    for (int v = 0; v < nodes; ++v) {
        found.edge_of.push_back(mate[v] / 2);
        found.cost += mate[v] % 2 == 0 ? edges[mate[v] / 2].cost : 0;
    }
    for (int k = 0; k < (int)edges.size(); ++k) {
        // The prices of the blossoms that hold both nodes are on top of theirs.
        int64_t over = slack(k);
        vector<int> around_a;
        for (int b = parent[edges[k].a]; b != NONE; b = parent[b]) {
            around_a.push_back(b);
        }
        for (int b = parent[edges[k].b]; b != NONE; b = parent[b]) {
            over += std::ranges::find(around_a, b) != around_a.end() ? 2 * price[b] : 0;
        }
        found.dearer.push_back(over / 2);
    }
    return found;
}

} // namespace

optional<PerfectMatching> cheapest_perfect_matching(size_t nodes, const vector<MatchingEdge>& edges) {
    Matcher matcher(nodes, edges);
    if (!matcher.match()) {
        return std::nullopt;
    }
    return matcher.result();
}

} // namespace multipass
} // namespace vg
