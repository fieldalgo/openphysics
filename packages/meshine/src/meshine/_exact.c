/* Copyright 2026 Yongha Kim (FieldAlgo)
 * SPDX-License-Identifier: Apache-2.0
 *
 * Exact legalization of a planar triangulation (see _canonical_delaunay.py).
 *
 * _predicates.c holds J. R. Shewchuk's adaptive exact orient2d and incircle (public domain).
 * They are exact only if every operation is rounded once: no fused multiply-add contraction
 * and no extended-precision registers. The pragmas below turn contraction off for each
 * compiler, and 32-bit x86 without SSE2 arithmetic is refused at build time.
 */
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#elif defined(_MSC_VER)
#pragma fp_contract (off)
#endif
#if defined(__i386__) && !defined(__SSE2_MATH__)
#error "exact predicates need SSE2 double arithmetic, not x87"
#endif

#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>
#include <stdlib.h>

#include "_predicates.c"

/* Flip the shared edge of triangles i and j when the exact rule says so (as _flip_exact):
 * i = (a, b, c) with the edge (b, c) opposite a at slot k, j holds d opposite the same edge.
 * Strictly convex quadrilateral; flip if d is inside the circle of abc, or on it and the new
 * diagonal's sorted index pair (a, d) is less than the old one's (b, c). */
static int should_flip(const double *P, int64_t a, int64_t b, int64_t c, int64_t d)
{
    double *pa = (double *)(P + 2*a), *pb = (double *)(P + 2*b);
    double *pc = (double *)(P + 2*c), *pd = (double *)(P + 2*d);
    if (orient2d(pa, pb, pc) <= 0 || orient2d(pa, pb, pd) <= 0 || orient2d(pa, pd, pc) <= 0)
        return 0;
    double det = incircle(pa, pb, pc, pd);
    if (det > 0)
        return 1;
    if (det < 0)
        return 0;
    int64_t lo1 = a < d ? a : d, hi1 = a < d ? d : a;
    int64_t lo2 = b < c ? b : c, hi2 = b < c ? c : b;
    return lo1 < lo2 || (lo1 == lo2 && hi1 < hi2);
}

static void join_slots(int64_t *nb, int64_t s, int64_t t)
{
    nb[s] = t;
    if (t >= 0)
        nb[t] = s;
}


/* ---- row order and adjacency, as _order_triangles and _topology ---- */

static int cmp_rows(const void *x, const void *y)
{
    const int64_t *a = (const int64_t *)x, *b = (const int64_t *)y;
    for (int t = 0; t < 3; t++)
        if (a[t] != b[t])
            return a[t] < b[t] ? -1 : 1;
    return 0;
}

static long long flip_all(const double *P, int64_t *T, int64_t *NB, Py_ssize_t slots)
{
    int64_t *stack = (int64_t *)malloc(sizeof(int64_t) * (size_t)(slots > 0 ? slots : 1) * 2);
    if (stack == NULL) {
        return -1;
    }
    Py_ssize_t top = 0, cap = slots * 2;
    long long flips = 0;
    int failed = 0;
    for (Py_ssize_t s = slots - 1; s >= 0; s--)
        if (NB[s] > s)                       /* each interior edge once */
            stack[top++] = s;
    while (top > 0) {
        int64_t s = stack[--top], r = NB[s];
        if (r < 0)
            continue;
        int64_t i = s / 3, k = s % 3, j = r / 3, q = r % 3;
        int64_t a = T[3*i + k], b = T[3*i + (k+1)%3], c = T[3*i + (k+2)%3], d = T[3*j + q];
        if (T[3*j + (q+1)%3] != c || T[3*j + (q+2)%3] != b)
            continue;                        /* not a matching edge pair: leave it */
        if (!should_flip(P, a, b, c, d))
            continue;
        int64_t n_ca = NB[3*i + (k+1)%3], n_ab = NB[3*i + (k+2)%3];
        int64_t n_bd = NB[3*j + (q+1)%3], n_dc = NB[3*j + (q+2)%3];
        /* i becomes (a, b, d), j becomes (a, d, c) */
        T[3*i] = a; T[3*i + 1] = b; T[3*i + 2] = d;
        T[3*j] = a; T[3*j + 1] = d; T[3*j + 2] = c;
        join_slots(NB, 3*i, n_bd);                 /* (b, d) opposite a in i */
        join_slots(NB, 3*i + 1, 3*j + 2);          /* (d, a) shared */
        join_slots(NB, 3*i + 2, n_ab);             /* (a, b) opposite d in i */
        join_slots(NB, 3*j, n_dc);                 /* (d, c) opposite a in j */
        join_slots(NB, 3*j + 1, n_ca);             /* (c, a) opposite d in j */
        flips++;
        if (top + 4 > cap) {
            Py_ssize_t grown = cap * 2 + 4;
            int64_t *more = (int64_t *)realloc(stack, sizeof(int64_t) * (size_t)grown);
            if (more == NULL) {
                failed = 1;
                break;
            }
            stack = more;
            cap = grown;
        }
        stack[top++] = 3*i; stack[top++] = 3*i + 2; stack[top++] = 3*j; stack[top++] = 3*j + 1;
    }
    free(stack);
    return failed ? -1 : flips;
}

static int cmp_int64(const void *x, const void *y)
{
    int64_t a = *(const int64_t *)x, b = *(const int64_t *)y;
    return a < b ? -1 : (a > b);
}

static int get_buffer(PyObject *o, Py_buffer *b, int writable, Py_ssize_t itemsize)
{
    if (PyObject_GetBuffer(o, b, PyBUF_C_CONTIGUOUS | PyBUF_FORMAT | (writable ? PyBUF_WRITABLE : 0)) < 0)
        return -1;
    if (b->itemsize != itemsize) {
        PyBuffer_Release(b);
        PyErr_SetString(PyExc_ValueError, "canonical: unexpected element size");
        return -1;
    }
    return 0;
}

typedef struct { int64_t r[3]; int64_t idx; int64_t rot; } row_t;

static int cmp_row_t(const void *x, const void *y)
{
    return cmp_rows(((const row_t *)x)->r, ((const row_t *)y)->r);
}

/* canonical(points, triangles, qhull_neighbors, neighbors, indptr, indices) -> number of indices
 * points float64 (n, 2); triangles int64 (m, 3), CCW, replaced by the canonical rows;
 * qhull_neighbors int64 (m, 3): SciPy's neighbors of the input triangles (opposite each vertex);
 * neighbors int64 (m, 3) receives the triangle across the edge opposite each vertex of the
 * canonical rows, or -1; indptr int64 (n+1,) and indices int64 (>= 6m,) receive each vertex's
 * neighbours, ascending (as scipy's vertex_neighbor_vertices, sorted). */
static PyObject *canonical(PyObject *self, PyObject *args)
{
    PyObject *o[6];
    Py_buffer b[6];
    int got = 0;
    PyObject *result = NULL;
    row_t *R = NULL;
    int64_t *NB = NULL, *fill = NULL, *inv = NULL, *rot = NULL;
    if (!PyArg_ParseTuple(args, "OOOOOO", &o[0], &o[1], &o[2], &o[3], &o[4], &o[5]))
        return NULL;
    for (; got < 6; got++)
        if (get_buffer(o[got], &b[got], got == 1 || got >= 3, 8) < 0)
            goto done;
    Py_ssize_t n = b[0].len / 16, m = b[1].len / 24;
    if (b[0].len % 16 || b[1].len % 24 || b[2].len != b[1].len || b[3].len != b[1].len
            || b[4].len != (n + 1) * 8 || b[5].len < 6 * m * 8 || strcmp(b[0].format, "d") != 0) {
        PyErr_SetString(PyExc_ValueError, "canonical: array shapes do not match");
        goto done;
    }
    const double *P = (const double *)b[0].buf;
    int64_t *T = (int64_t *)b[1].buf;
    const int64_t *QN = (const int64_t *)b[2].buf;
    int64_t *NBR = (int64_t *)b[3].buf, *INDPTR = (int64_t *)b[4].buf, *IND = (int64_t *)b[5].buf;
    for (Py_ssize_t s = 0; s < 3*m; s++)
        if (T[s] < 0 || T[s] >= n || QN[s] < -1 || QN[s] >= m) {
            PyErr_SetString(PyExc_ValueError, "canonical: index out of range");
            goto done;
        }
    size_t mm = (size_t)(m > 0 ? m : 1);
    R = (row_t *)malloc(sizeof(row_t) * mm);
    NB = (int64_t *)malloc(sizeof(int64_t) * 3 * mm);
    inv = (int64_t *)malloc(sizeof(int64_t) * mm);
    rot = (int64_t *)malloc(sizeof(int64_t) * mm);
    fill = (int64_t *)calloc((size_t)(n + 1), sizeof(int64_t));
    if (R == NULL || NB == NULL || inv == NULL || rot == NULL || fill == NULL) {
        PyErr_NoMemory();
        goto done;
    }
    int bad = 0;
    long long flips = 0;
    Py_ssize_t count = 0;
    Py_BEGIN_ALLOW_THREADS
    /* slot adjacency from SciPy's triangle neighbours */
    for (Py_ssize_t s = 0; s < 3*m && !bad; s++) {
        int64_t i = s / 3, j = QN[s];
        NB[s] = -1;
        if (j < 0)
            continue;
        for (int t = 0; t < 3; t++)
            if (QN[3*j + t] == i)
                NB[s] = 3*j + t;
        if (NB[s] < 0)
            bad = 1;
    }
    if (!bad)
        flips = flip_all(P, T, NB, 3*m);
    if (!bad && flips >= 0) {
        /* rows rotated to their least vertex, then sorted; adjacency carried through */
        for (Py_ssize_t i = 0; i < m; i++) {
            const int64_t *t = T + 3*i;
            int f = t[0] <= t[1] ? (t[0] <= t[2] ? 0 : 2) : (t[1] <= t[2] ? 1 : 2);
            R[i].r[0] = t[f]; R[i].r[1] = t[(f+1)%3]; R[i].r[2] = t[(f+2)%3];
            R[i].idx = i;
            R[i].rot = f;
        }
        qsort(R, (size_t)m, sizeof(row_t), cmp_row_t);
        for (Py_ssize_t p = 0; p < m; p++) {
            inv[R[p].idx] = p;
            rot[R[p].idx] = R[p].rot;
        }
        for (Py_ssize_t v = 0; v <= n; v++)
            INDPTR[v] = 0;
        for (Py_ssize_t p = 0; p < m; p++) {
            int64_t i = R[p].idx, f = R[p].rot;
            for (int kk = 0; kk < 3; kk++) {
                T[3*p + kk] = R[p].r[kk];
                int64_t s2 = NB[3*i + (kk + f) % 3];
                NBR[3*p + kk] = s2 < 0 ? -1 : inv[s2 / 3];
            }
        }
        /* vertex neighbours: each edge once (boundary, or the lower canonical slot) */
        for (int pass = 0; pass < 2; pass++) {
            for (Py_ssize_t p = 0; p < m; p++) {
                int64_t i = R[p].idx, f = R[p].rot;
                for (int kk = 0; kk < 3; kk++) {
                    int64_t s2 = NB[3*i + (kk + f) % 3], other = -1;
                    if (s2 >= 0)
                        other = 3*inv[s2 / 3] + ((s2 % 3) - rot[s2 / 3] + 3) % 3;
                    if (other >= 0 && other < 3*p + kk)
                        continue;
                    int64_t u = T[3*p + (kk+1)%3], v = T[3*p + (kk+2)%3];
                    if (pass == 0) {
                        INDPTR[u + 1]++;
                        INDPTR[v + 1]++;
                    } else {
                        IND[fill[u]++] = v;
                        IND[fill[v]++] = u;
                    }
                }
            }
            if (pass == 0)
                for (Py_ssize_t v = 0; v < n; v++) {
                    INDPTR[v + 1] += INDPTR[v];
                    fill[v] = INDPTR[v];
                }
        }
        for (Py_ssize_t v = 0; v < n; v++)
            qsort(IND + INDPTR[v], (size_t)(INDPTR[v + 1] - INDPTR[v]), sizeof(int64_t), cmp_int64);
        count = (Py_ssize_t)INDPTR[n];
    }
    Py_END_ALLOW_THREADS
    if (bad) {
        PyErr_SetString(PyExc_ValueError, "canonical: inconsistent neighbours");
        goto done;
    }
    if (flips < 0) {
        PyErr_NoMemory();
        goto done;
    }
    result = PyLong_FromSsize_t(count);
done:
    free(R);
    free(NB);
    free(inv);
    free(rot);
    free(fill);
    for (int t = 0; t < got; t++)
        PyBuffer_Release(&b[t]);
    return result;
}

static PyMethodDef methods[] = {
    {"canonical", canonical, METH_VARARGS, "Canonical topology (order, exact flips, order, adjacency) in place."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {PyModuleDef_HEAD_INIT, "_exact", NULL, -1, methods};

PyMODINIT_FUNC PyInit__exact(void)
{
    exactinit();
    return PyModule_Create(&module);
}
