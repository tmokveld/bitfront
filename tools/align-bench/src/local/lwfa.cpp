// Benchmark only. The upstream implementation is header-only; use the
// parameters and reusable buffers of cpp/bench/bench.hpp, not Python bindings.
#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <lbiwfa.hpp>
#include <score.hpp>

namespace {
constexpr int32_t x = bowtie_wfa.x, o = bowtie_wfa.o, e = bowtie_wfa.e;
constexpr int32_t j = bowtie_wfa.j, p = bowtie_wfa.p;
static_assert(bowtie_score.l_c == 2 && bowtie_score.x_c == 6 &&
              bowtie_score.o_c == 5 && bowtie_score.e_c == 3);

struct Tables {
    BiTable<p> forward, reverse;

    void prepare(int32_t n, int32_t m) {
        // Upstream reset() reserves ceil((n+m)/2) diagonals on each side.
        // The stop test is 2*s-o-p < best, and a local start can reach
        // |d|=s/j. Reserve the extra rounds, including on tiny inputs.
        // Recursive resets never shrink these tables.
        constexpr int32_t extra = (o + p + j - 1) / j;
        if (forward.mid < (n + m + 1) / 2 + extra) {
            forward.reset(n, m + 2 * extra);
            reverse.reset(n, m + 2 * extra);
        }
    }
};

struct Workspace {
    FrontXM matches;
    Front ins, del;
    std::unique_ptr<Tables> tables;
    std::string path;
};
} // namespace

extern "C" {
Workspace *bf_lwfa_new(bool bidirectional) noexcept {
    auto *w = new Workspace;
    if (bidirectional) w->tables = std::make_unique<Tables>();
    return w;
}

void bf_lwfa_free(Workspace *w) noexcept { delete w; }

int32_t bf_lwfa_run(Workspace *w, const char *query, int32_t n, const char *target, int32_t m,
                    bool trace, const char **path, size_t *length) noexcept {
    const std::string_view q(query, n), t(target, m);
    int32_t penalty;
    if (w->tables) {
        auto &bi = *w->tables;
        bi.prepare(n, m);
        w->path.resize(n + m);
        auto *end = lbiwfa<x, o, e, j, p>(q, t, 'L', 'L', bi.forward, bi.reverse,
                                         w->matches, w->ins, w->del, w->path.data());
        w->path.resize(end - w->path.data());
        // The bidirectional entry point returns a path, not a score.
        penalty = eval_score<x, o, e, j>(w->path, q, t);
    } else {
        auto [s, d, f] = lwfa<x, o, e, j>(q, t, 'L', 'L', w->matches, w->ins, w->del);
        penalty = s;
        if (trace) {
            w->path = track<x, o, e, j>('L', 'L', s, d, f, w->matches, w->ins, w->del, m, n);
            std::reverse(w->path.begin(), w->path.end());
        }
    }
    *path = w->path.data();
    *length = w->path.size();
    return score_wavefront2canonical<bowtie_score.l_c>(penalty, m, n);
}
}
