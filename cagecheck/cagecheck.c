/*
 * cagecheck.c: an exact checker for a large cage witness, a k-regular graph of girth exactly g on n vertices,
 * written as in the Leaps in Bounds registry: the graph in sparse6 on the first line, then automorphisms of it,
 * one per line, each the images of the vertices 0, 1, ..., n - 1 in decimal, separated by spaces.
 *
 * Build:  cc -O2 -o cagecheck cagecheck.c
 * Run:    ./cagecheck [-m MB] [-r MAXROOTS] FILE N K G
 *         FILE must be a regular file (it is read several times).  N, K, G: the claimed vertex count, degree, girth.
 *         -m: memory for the large arrays, in MB (default 3000).  -r: most orbits it searches from (default 64).
 * Output: one line per check, then "PASS" (exit status 0) or "FAIL: reason" (exit status 1).
 *
 * What it checks, exactly (no hashing or sampling):
 *  1. The first line is sparse6 for a graph on N vertices; every unit is in range (none reaches n before the end),
 *     the padding is fewer than 6 bits, all ones; no loops, no repeated edges; every vertex has degree K.
 *  2. Each later nonempty line is a permutation of 0..N-1 (N numbers, each once) that maps every edge onto an edge.
 *     As it is a bijection of the vertices and the edges are finite, it then maps the edges onto themselves.
 *  3. The orbits of the group the permutations generate (union-find), and the least vertex of each orbit.
 *  4. The girth: a breadth-first search from the least vertex of each orbit, level by level.  At level d, an edge
 *     between two vertices of level d closes a cycle of length at most 2d + 1, and a vertex of level d + 1 with two
 *     neighbours in level d one of length at most 2d + 2 (follow both back to the root, to the last vertex the
 *     paths share).  So each search gives a value at least the girth, and a search from a vertex of a shortest cycle
 *     gives the girth: the cycle's vertex opposite the root (or its two middle vertices) is found that way, at the
 *     latest, at its distance from the root.  An automorphism maps a shortest cycle through one vertex to one
 *     through its image, so the least value over one vertex per orbit is the girth.
 *  5. Connectivity: the search from vertex 0 runs to the end and must reach all N vertices.
 *
 * Memory: the graph is never held in memory.  Every step that needs the edges reads the sparse6 line again (a
 * "pass"), and each pass must give the same edges as the first (their number and the exact sums of their ends).
 * Arrays: degrees (1 byte a vertex), the permutation being tested (4 bytes a vertex) with the neighbour lists of
 * a block of vertices (4 K bytes a vertex; as many blocks as the memory needs, each one pass to build and one to
 * test), union-find (4 bytes a vertex), and the search (2 bits a vertex).  It needs 64 <= N < 2^32 and 2 <= K <= 254.
 */
#define _FILE_OFFSET_BITS 64
#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#define BUFSIZE (16u << 20) /* bytes read at a time */
#define BATCH (1u << 20)    /* edges decoded at a time */
#define MAXLINES 1000       /* most automorphism lines */

static double t_start;

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static void fail(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    printf("FAIL: ");
    vprintf(fmt, ap);
    printf("\n");
    va_end(ap);
    exit(1);
}

static void *xalloc(uint64_t bytes, const char *what) {
    void *p = malloc(bytes ? bytes : 1);
    if (!p) fail("out of memory for %s (%" PRIu64 " MB)", what, bytes >> 20);
    return p;
}

/* ---------- buffered reading from an offset of the file ---------- */
typedef struct {
    int fd;
    unsigned char *buf;
    size_t len, pos;
    size_t nl; /* index of the first newline at or after pos in buf (len if none), or SIZE_MAX if not known */
    uint64_t off; /* file offset of buf[0] */
} Reader;

static void rd_seek(Reader *r, uint64_t off) {
    if (lseek(r->fd, (off_t)off, SEEK_SET) < 0) fail("cannot seek: %s", strerror(errno));
    r->off = off;
    r->len = r->pos = 0;
    r->nl = SIZE_MAX;
}

static int rd_slow(Reader *r) {
    r->off += r->len;
    r->pos = r->len = 0;
    r->nl = SIZE_MAX;
    ssize_t k;
    do k = read(r->fd, r->buf, BUFSIZE); while (k < 0 && errno == EINTR);
    if (k < 0) fail("read error: %s", strerror(errno));
    if (k == 0) return -1;
    r->len = (size_t)k;
    return r->buf[r->pos++];
}

#define RD_GETC(r) ((r)->pos < (r)->len ? (int)(r)->buf[(r)->pos++] : rd_slow(r))

static uint64_t rd_tell(const Reader *r) { return r->off + r->pos; }

/* ---------- sparse6 ---------- */
typedef struct {
    Reader *r;
    uint64_t n, xmask, v, acc;
    int w, L, nbits, done;
    uint64_t end; /* file offset just after the sparse6 line */
} S6;

static int s6_byte(Reader *r) {
    int c = RD_GETC(r);
    if (c < 63 || c > 126) fail("sparse6: bad character in the header");
    return c - 63;
}

/* Read the header at the start of the file; leaves the decoder before the first unit. */
static void s6_open(S6 *s, Reader *r) {
    memset(s, 0, sizeof *s);
    s->r = r;
    rd_seek(r, 0);
    int c = RD_GETC(r);
    if (c == '>') { /* optional ">>sparse6<<" */
        const char *rest = ">sparse6<<";
        for (const char *p = rest; *p; p++)
            if (RD_GETC(r) != *p) fail("sparse6: bad header");
        c = RD_GETC(r);
    }
    if (c != ':') fail("the first line is not sparse6 (it must start with ':')");
    uint64_t n = (uint64_t)s6_byte(r);
    if (n == 63) {
        uint64_t b = (uint64_t)s6_byte(r);
        if (b != 63) {
            n = (b << 12) | ((uint64_t)s6_byte(r) << 6) | (uint64_t)s6_byte(r);
        } else {
            n = 0;
            for (int i = 0; i < 6; i++) n = (n << 6) | (uint64_t)s6_byte(r);
        }
    }
    s->n = n;
    if (n < 64 || n >= 0xffffffffu) fail("this checker needs 64 <= n < 2^32 (n = %" PRIu64 ")", n);
    while ((1ull << s->w) < n) s->w++; /* bits for n - 1 */
    s->L = s->w + 1;
    s->xmask = (1ull << s->w) - 1;
}

/* Up to cap edges (x < v) into xs, vs; 0 once the line has ended.  Fails on anything outside the format.
   The data is a sequence of units of L = w + 1 bits, (b, x): b = 1 increments the current vertex v; then x > v
   moves v to x, and x < v gives the edge {x, v}.  The line is read a buffer at a time, up to its newline; the
   characters are checked to be in 63..126 before any edge of the batch is returned. */
static size_t s6_edges(S6 *s, uint32_t *restrict xs, uint32_t *restrict vs, size_t cap) {
    if (s->done) return 0;
    Reader *r = s->r;
    /* the decoder's state in local variables, written back at the end */
    uint64_t acc = s->acc, v = s->v;
    int nbits = s->nbits;
    const int L = s->L, w = s->w;
    const uint64_t xmask = s->xmask, n = s->n;
    size_t m = 0;
    unsigned bad = 0;
    while (m < cap) {
        if (r->pos >= r->len) {
            if (rd_slow(r) < 0) goto end_of_line; /* the end of the file ends the line */
            r->pos--;
        }
        if (r->nl == SIZE_MAX || r->nl < r->pos) {
            const unsigned char *q = memchr(r->buf + r->pos, '\n', r->len - r->pos);
            r->nl = q ? (size_t)(q - r->buf) : r->len;
        }
        const unsigned char *p = r->buf + r->pos, *stop = r->buf + r->nl;
        while (p < stop) {
            unsigned c = (unsigned)*p++ - 63u; /* above 63 (or wrapped around) if not a sparse6 character */
            bad |= c;
            acc = (acc << 6) | (uint64_t)(c & 63u);
            nbits += 6;
            if (nbits >= L) {
                nbits -= L;
                uint64_t unit = acc >> nbits;
                acc &= (1ull << nbits) - 1;
                uint64_t x = unit & xmask;
                v += unit >> w;
                if (v >= n || x >= n) {
                    if (bad & ~63u) break;
                    fail("sparse6: a unit names a vertex >= n before the end of the data");
                }
                if (x >= v) {
                    if (x == v && !(bad & ~63u)) fail("not simple: a loop at vertex %" PRIu64, x);
                    v = x;
                } else {
                    xs[m] = (uint32_t)x;
                    vs[m] = (uint32_t)v;
                    if (++m == cap) break;
                }
            }
        }
        if (bad & ~63u) fail("sparse6: a character outside 63..126");
        r->pos = (size_t)(p - r->buf);
        if (r->nl < r->len && r->pos == r->nl) { /* at the newline */
            r->pos++;
            goto end_of_line;
        }
    }
    goto out;
end_of_line:
    if (nbits >= 6) fail("sparse6: %d bits left after the last unit (padding must be under 6)", nbits);
    if (acc != (1ull << nbits) - 1) fail("sparse6: the padding bits are not all 1");
    s->done = 1;
    s->end = rd_tell(r);
out:
    s->acc = acc;
    s->nbits = nbits;
    s->v = v;
    return m;
}

/* ---------- the graph and its passes ---------- */
typedef struct {
    const char *path;
    int fd;
    Reader rd;
    uint64_t n, K, m;               /* vertices, degree, edges */
    uint64_t sumx, sumv;            /* exact sums of the edge ends, from pass 1 */
    uint64_t lineoff[MAXLINES], linelen[MAXLINES];
    int nlines, passes;
    uint32_t *xs, *vs;
} Graph;

typedef void (*EdgeFn)(void *ctx, const uint32_t *xs, const uint32_t *vs, size_t m);

/* One pass over the edges, calling fn on batches.  Checks that the edges are those of pass 1. */
static void graph_pass(Graph *g, EdgeFn fn, void *ctx) {
    S6 s;
    s6_open(&s, &g->rd);
    uint64_t m = 0, sx = 0, sv = 0;
    size_t k;
    while ((k = s6_edges(&s, g->xs, g->vs, BATCH)) > 0) {
        for (size_t i = 0; i < k; i++) { sx += g->xs[i]; sv += g->vs[i]; }
        m += k;
        fn(ctx, g->xs, g->vs, k);
    }
    g->passes++;
    if (m != g->m || sx != g->sumx || sv != g->sumv) fail("the file changed between passes");
}

/* Pass 1: n, simple, K-regular; also finds the automorphism lines. */
typedef struct {
    uint8_t *deg;
    uint64_t K, curv, grpn;
    uint32_t grp[256];
} Pass1;

static void p1_flush(Pass1 *p) {
    for (uint64_t i = 1; i < p->grpn; i++) { /* insertion sort: at most K entries */
        uint32_t y = p->grp[i];
        uint64_t j = i;
        for (; j > 0 && p->grp[j - 1] > y; j--) p->grp[j] = p->grp[j - 1];
        p->grp[j] = y;
    }
    for (uint64_t i = 1; i < p->grpn; i++)
        if (p->grp[i] == p->grp[i - 1])
            fail("not simple: the edge {%u, %" PRIu64 "} is repeated", p->grp[i], p->curv);
    p->grpn = 0;
}

static void p1_edges(void *ctx, const uint32_t *xs, const uint32_t *vs, size_t m) {
    Pass1 *p = ctx;
    for (size_t i = 0; i < m; i++) {
        uint32_t x = xs[i], v = vs[i];
        /* the larger end v never decreases along the data, so the edges {x, v} of one v come together */
        if (v != p->curv) {
            if (v < p->curv) fail("internal: v decreased");
            p1_flush(p);
            p->curv = v;
        }
        if (p->grpn >= p->K) fail("vertex %u has more than %" PRIu64 " neighbours", v, p->K);
        p->grp[p->grpn++] = x;
        if (++p->deg[x] > p->K) fail("vertex %u has more than %" PRIu64 " neighbours", x, p->K);
        if (++p->deg[v] > p->K) fail("vertex %u has more than %" PRIu64 " neighbours", v, p->K);
    }
}

static void pass1(Graph *g, uint64_t N) {
    double t = now();
    S6 s;
    s6_open(&s, &g->rd);
    g->n = s.n;
    if (g->n != N) fail("the graph has %" PRIu64 " vertices, not %" PRIu64, g->n, N);
    Pass1 p = {0};
    p.K = g->K;
    p.deg = xalloc(g->n, "degrees");
    memset(p.deg, 0, g->n);
    size_t k;
    g->m = g->sumx = g->sumv = 0;
    while ((k = s6_edges(&s, g->xs, g->vs, BATCH)) > 0) {
        for (size_t i = 0; i < k; i++) { g->sumx += g->xs[i]; g->sumv += g->vs[i]; }
        g->m += k;
        p1_edges(&p, g->xs, g->vs, k);
    }
    p1_flush(&p);
    for (uint64_t v = 0; v < g->n; v++)
        if (p.deg[v] != g->K) fail("vertex %" PRIu64 " has degree %d, not %" PRIu64, v, p.deg[v], g->K);
    free(p.deg);
    if (2 * g->m != g->n * g->K) fail("internal: edge count");
    g->passes = 1;
    /* the other lines: their offsets and lengths, skipping empty lines */
    Reader *r = &g->rd;
    rd_seek(r, s.end);
    uint64_t start = s.end;
    for (;;) {
        if (r->pos >= r->len) {
            if (rd_slow(r) < 0) break;
            r->pos--;
        }
        unsigned char *q = memchr(r->buf + r->pos, '\n', r->len - r->pos);
        if (!q) { r->pos = r->len; continue; }
        uint64_t end = r->off + (uint64_t)(q - r->buf);
        if (end > start) {
            if (g->nlines >= MAXLINES) fail("more than %d lines", MAXLINES);
            g->lineoff[g->nlines] = start;
            g->linelen[g->nlines++] = end - start;
        }
        r->pos = (size_t)(q - r->buf) + 1;
        start = end + 1;
    }
    uint64_t end = rd_tell(r);
    if (end > start) { /* a last line without a newline */
        if (g->nlines >= MAXLINES) fail("more than %d lines", MAXLINES);
        g->lineoff[g->nlines] = start;
        g->linelen[g->nlines++] = end - start;
    }
    printf("graph: n = %" PRIu64 ", %" PRIu64 " edges, no loops, no repeated edges, %" PRIu64 "-regular; "
           "%d more lines (%.1f s)\n", g->n, g->m, g->K, g->nlines, now() - t);
    fflush(stdout);
}

/* ---------- permutations ---------- */
/* Parse line j: n decimal numbers below n, separated by spaces or tabs.  For each i, image[i] goes to perm (if not
   NULL), is checked against seen (if not NULL: each value once), and is joined to i in the union-find uf (if not NULL). */
static uint32_t uf_find(uint32_t *p, uint32_t x) {
    while (p[x] != x) {
        p[x] = p[p[x]];
        x = p[x];
    }
    return x;
}

static void read_perm(Graph *g, int j, uint32_t *perm, uint64_t *seen, uint32_t *uf) {
    Reader *r = &g->rd;
    rd_seek(r, g->lineoff[j]);
    uint64_t left = g->linelen[j], count = 0, val = 0;
    int digits = 0;
    for (uint64_t i = 0; i <= left; i++) {
        int c = i < left ? RD_GETC(r) : ' ';
        if (c >= '0' && c <= '9') {
            val = val * 10 + (uint64_t)(c - '0');
            if (++digits > 12) fail("automorphism %d: a number with more than 12 digits", j + 1);
            continue;
        }
        if (c != ' ' && c != '\t') fail("automorphism %d: character %d is not a digit, space or tab", j + 1, c);
        if (!digits) continue;
        if (count >= g->n) fail("automorphism %d: more than %" PRIu64 " numbers", j + 1, g->n);
        if (val >= g->n) fail("automorphism %d: image %" PRIu64 " is not a vertex", j + 1, val);
        if (perm) perm[count] = (uint32_t)val;
        if (seen) {
            if (seen[val >> 6] >> (val & 63) & 1) fail("automorphism %d: %" PRIu64 " is an image twice", j + 1, val);
            seen[val >> 6] |= 1ull << (val & 63);
        }
        if (uf) {
            uint32_t a = uf_find(uf, (uint32_t)count), b = uf_find(uf, (uint32_t)val);
            if (a < b) uf[b] = a; else if (b < a) uf[a] = b; /* the root of a set is its least vertex */
        }
        count++;
        val = 0;
        digits = 0;
    }
    if (count != g->n) fail("automorphism %d gives %" PRIu64 " images, not %" PRIu64, j + 1, count, g->n);
}

typedef struct {
    uint32_t *perm, *rows;
    uint8_t *cnt;
    uint64_t a, B, K;
    int j;
} AutCtx;

/* Build: the neighbour lists of the vertices a .. a + B - 1. */
static void aut_build(void *ctx, const uint32_t *xs, const uint32_t *vs, size_t m) {
    AutCtx *c = ctx;
    for (size_t i = 0; i < m; i++) {
        uint64_t x = xs[i] - c->a, v = vs[i] - c->a; /* wraps around when below a */
        if (xs[i] >= c->a && x < c->B) {
            if (c->cnt[x] >= c->K) fail("internal: block row overflow");
            c->rows[x * c->K + c->cnt[x]++] = vs[i];
        }
        if (vs[i] >= c->a && v < c->B) {
            if (c->cnt[v] >= c->K) fail("internal: block row overflow");
            c->rows[v * c->K + c->cnt[v]++] = xs[i];
        }
    }
}

/* Test: every edge {x, v} with perm(x) in the block goes to an edge {perm(x), perm(v)}. */
static void aut_test(void *ctx, const uint32_t *xs, const uint32_t *vs, size_t m) {
    AutCtx *c = ctx;
    const uint32_t *perm = c->perm;
    for (size_t i = 0; i < m; i++) {
        if (i + 32 < m) __builtin_prefetch(&perm[xs[i + 32]]);
        if (i + 16 < m) { /* perm[xs[i + 16]] was fetched 16 steps ago: fetch its row */
            uint32_t q = perm[xs[i + 16]];
            if (q >= c->a && q - c->a < c->B) __builtin_prefetch(c->rows + (uint64_t)(q - c->a) * c->K);
        }
        uint32_t px = perm[xs[i]];
        if (px < c->a || px - c->a >= c->B) continue;
        uint32_t pv = perm[vs[i]];
        const uint32_t *row = c->rows + (uint64_t)(px - c->a) * c->K;
        uint64_t t = 0;
        while (t < c->K && row[t] != pv) t++;
        if (t == c->K)
            fail("automorphism %d maps the edge {%u, %u} to {%u, %u}, which is not an edge", c->j + 1, xs[i], vs[i], px, pv);
    }
}

static void check_automorphism(Graph *g, int j, uint64_t membytes) {
    double t = now();
    uint64_t n = g->n, K = g->K;
    AutCtx c = {0};
    c.K = K;
    c.j = j;
    c.perm = xalloc(4 * n, "the permutation");
    uint64_t *seen = xalloc(8 * ((n + 63) / 64), "a bitmap");
    memset(seen, 0, 8 * ((n + 63) / 64));
    read_perm(g, j, c.perm, seen, NULL);
    free(seen);
    /* count == n distinct values below n: a bijection */
    uint64_t fixed = 4 * n + (64u << 20);
    if (membytes <= fixed) fail("memory limit too small for automorphism checks (need more than %" PRIu64 " MB)", fixed >> 20);
    c.B = (membytes - fixed) / (4 * K + 1);
    if (c.B > n) c.B = n;
    c.rows = xalloc(4 * K * c.B, "neighbour lists");
    c.cnt = xalloc(c.B, "counts");
    int blocks = 0;
    for (c.a = 0; c.a < n; c.a += c.B) {
        uint64_t B = c.B;
        if (c.a + B > n) c.B = n - c.a;
        memset(c.cnt, 0, c.B);
        graph_pass(g, aut_build, &c);
        for (uint64_t v = 0; v < c.B; v++)
            if (c.cnt[v] != K) fail("internal: block row of %" PRIu64 " incomplete", c.a + v);
        graph_pass(g, aut_test, &c);
        c.B = B;
        blocks++;
    }
    free(c.rows);
    free(c.cnt);
    free(c.perm);
    printf("automorphism %d: a permutation of the %" PRIu64 " vertices that maps every edge to an edge "
           "(%d blocks, %d passes, %.1f s)\n", j + 1, n, blocks, 2 * blocks, now() - t);
    fflush(stdout);
}

/* ---------- breadth-first search, 2 bits a vertex: 0 unseen, 1 level d, 2 level d + 1, 3 earlier ---------- */
typedef struct {
    uint8_t *st;
    uint64_t found;
    int odd, even;
} BfsCtx;

#define ST(s, x) (((s)[(x) >> 2] >> (((x) & 3) << 1)) & 3)
#define SET2(s, x) ((s)[(x) >> 2] |= (uint8_t)(2 << (((x) & 3) << 1))) /* only from state 0 */

static void bfs_edges(void *ctx, const uint32_t *xs, const uint32_t *vs, size_t m) {
    BfsCtx *b = ctx;
    uint8_t *st = b->st;
    for (size_t i = 0; i < m; i++) {
        if (i + 16 < m) __builtin_prefetch(&st[xs[i + 16] >> 2]);
        uint32_t x = xs[i], v = vs[i];
        int sx = ST(st, x), sv = ST(st, v);
        if (sx == 1) {
            if (sv == 1) b->odd = 1;
            else if (sv == 0) { SET2(st, v); b->found++; }
            else if (sv == 2) b->even = 1;
        } else if (sv == 1) {
            if (sx == 0) { SET2(st, x); b->found++; }
            else if (sx == 2) b->even = 1;
        }
    }
}

/* Search from root.  Returns the value (the least 2d + 1 or 2d + 2 found, or 0 if none); if to_end, runs until no
   new vertex is found and gives the number of vertices reached and the levels. */
static uint64_t bfs(Graph *g, uint32_t root, int to_end, uint64_t *reached, int *levels) {
    uint64_t n = g->n, bytes = (n + 3) / 4, value = 0, total = 1;
    BfsCtx b = {0};
    b.st = xalloc(bytes, "the search");
    memset(b.st, 0, bytes);
    b.st[root >> 2] |= (uint8_t)(1 << ((root & 3) << 1));
    uint8_t next[256]; /* per 2-bit field: 1 -> 3, 2 -> 1, 0 and 3 unchanged */
    for (int x = 0; x < 256; x++) {
        int y = 0;
        for (int f = 0; f < 4; f++) {
            int s = (x >> (2 * f)) & 3;
            y |= (s == 1 ? 3 : s == 2 ? 1 : s) << (2 * f);
        }
        next[x] = (uint8_t)y;
    }
    int d;
    for (d = 0;; d++) {
        b.found = 0;
        b.odd = b.even = 0;
        graph_pass(g, bfs_edges, &b);
        if (!value && b.odd) value = 2 * (uint64_t)d + 1;
        if (!value && b.even) value = 2 * (uint64_t)d + 2;
        total += b.found;
        for (uint64_t i = 0; i < bytes; i++) b.st[i] = next[b.st[i]];
        if (!b.found || (value && !to_end)) break;
    }
    free(b.st);
    if (reached) *reached = total;
    if (levels) *levels = d;
    return value;
}

int main(int argc, char **argv) {
    t_start = now();
    uint64_t mem_mb = 3000, maxroots = 64;
    int opt;
    while ((opt = getopt(argc, argv, "m:r:")) != -1) {
        if (opt == 'm') mem_mb = strtoull(optarg, NULL, 10);
        else if (opt == 'r') maxroots = strtoull(optarg, NULL, 10);
        else { fprintf(stderr, "usage: cagecheck [-m MB] [-r MAXROOTS] FILE N K G\n"); return 2; }
    }
    if (argc - optind != 4) { fprintf(stderr, "usage: cagecheck [-m MB] [-r MAXROOTS] FILE N K G\n"); return 2; }
    Graph g = {0};
    g.path = argv[optind];
    uint64_t N = strtoull(argv[optind + 1], NULL, 10), G = strtoull(argv[optind + 3], NULL, 10);
    g.K = strtoull(argv[optind + 2], NULL, 10);
    if (g.K < 2 || g.K > 254 || G < 3) fail("need 2 <= K <= 254 and G >= 3"); /* degrees are counted in bytes */
    printf("cagecheck: %s, claimed n = %" PRIu64 ", k = %" PRIu64 ", girth %" PRIu64 "; memory %" PRIu64 " MB\n",
           g.path, N, g.K, G, mem_mb);
    g.fd = open(g.path, O_RDONLY);
    if (g.fd < 0) fail("cannot open %s: %s", g.path, strerror(errno));
    struct stat sb;
    if (fstat(g.fd, &sb) < 0 || !S_ISREG(sb.st_mode)) fail("%s is not a regular file", g.path);
    printf("file: %" PRIu64 " bytes\n", (uint64_t)sb.st_size);
    g.rd.fd = g.fd;
    g.rd.buf = xalloc(BUFSIZE, "the read buffer");
    g.xs = xalloc(4ull * BATCH, "edges");
    g.vs = xalloc(4ull * BATCH, "edges");

    pass1(&g, N);
    uint64_t n = g.n;
    if (n + n / 8 + (64u << 20) > (mem_mb << 20)) fail("memory limit too small");

    for (int j = 0; j < g.nlines; j++) check_automorphism(&g, j, mem_mb << 20);

    /* orbits */
    double t = now();
    uint32_t *uf = xalloc(4 * n, "union-find");
    for (uint64_t i = 0; i < n; i++) uf[i] = (uint32_t)i;
    for (int j = 0; j < g.nlines; j++) read_perm(&g, j, NULL, NULL, uf);
    uint64_t orbits = 0;
    uint32_t *roots = xalloc(4 * (maxroots + 1), "roots");
    for (uint64_t i = 0; i < n; i++)
        if (uf[i] == i) {
            if (orbits < maxroots) roots[orbits] = (uint32_t)i;
            orbits++;
        }
    free(uf);
    printf("orbits of the group generated by the %d automorphisms: %" PRIu64 " (%.1f s)\n", g.nlines, orbits, now() - t);
    if (orbits > maxroots) fail("%" PRIu64 " orbits, more than the %" PRIu64 " searches allowed (-r)", orbits, maxroots);

    /* girth, and connectivity from vertex 0 (always the least vertex of its orbit, so roots[0] = 0) */
    uint64_t girth = 0, reached = 0;
    int levels = 0;
    for (uint64_t i = 0; i < orbits; i++) {
        t = now();
        int passes = g.passes;
        uint64_t val = bfs(&g, roots[i], i == 0, i == 0 ? &reached : NULL, i == 0 ? &levels : NULL);
        printf("search from vertex %u: shortest closed walk found has length %" PRIu64 " (%d passes, %.1f s)\n", roots[i],
               val, g.passes - passes, now() - t);
        fflush(stdout);
        if (val && (!girth || val < girth)) girth = val;
    }
    printf("connected: %s (the search from vertex 0 reached %" PRIu64 " of %" PRIu64 " vertices; eccentricity %d)\n",
           reached == n ? "yes" : "NO", reached, n, levels);
    printf("girth: %" PRIu64 "\n", girth);
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    printf("passes over the sparse6 line: %d; time %.1f s; peak memory %ld MB\n", g.passes, now() - t_start,
           ru.ru_maxrss / 1024);
    if (reached != n) fail("the graph is not connected");
    if (!girth) fail("the graph has no cycle");
    if (girth != G) fail("the girth is %" PRIu64 ", not %" PRIu64, girth, G);
    printf("PASS: a connected %" PRIu64 "-regular graph of girth exactly %" PRIu64 " on %" PRIu64 " vertices\n", g.K, G, n);
    return 0;
}
