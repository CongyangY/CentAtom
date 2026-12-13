#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>
#include <string.h>

static const unsigned char base[256] = {
    ['A'] = 1, ['a'] = 1, ['C'] = 2, ['c'] = 2,
    ['G'] = 3, ['g'] = 3, ['T'] = 4, ['t'] = 4
};

typedef struct {
    uint64_t forward, reverse;
    int valid;
} Rolling;

static inline int64_t advance(Rolling *word, unsigned char c, int k, uint64_t mask) {
    unsigned v = base[c];
    if (!v) {
        word->forward = word->reverse = word->valid = 0;
        return -1;
    }
    word->forward = ((word->forward << 2) | (v - 1)) & mask;
    word->reverse = (word->reverse >> 2) | ((uint64_t)(4 - v) << (2 * (k - 1)));
    if (word->valid < k) word->valid++;
    if (word->valid < k) return -1;
    return (int64_t)(word->forward < word->reverse ? word->forward : word->reverse);
}

static PyObject *encode(PyObject *self, PyObject *args) {
    const unsigned char *sequence;
    Py_ssize_t length, step;
    int k;
    Py_buffer output;
    if (!PyArg_ParseTuple(args, "y#inw*", &sequence, &length, &k, &step, &output)) {
        return NULL;
    }
    if (k < 1 || k > 31 || step < 1) {
        PyBuffer_Release(&output);
        return PyErr_Format(PyExc_ValueError, "Invalid k or step");
    }
    Py_ssize_t size = length < k ? 0 : 1 + (length - k) / step;
    if (!PyBuffer_IsContiguous(&output, 'C') || output.len != size * sizeof(int64_t)) {
        PyBuffer_Release(&output);
        return PyErr_Format(PyExc_ValueError, "Invalid canonical k-mer output buffer");
    }
    const uint64_t mask = (UINT64_C(1) << (2 * k)) - 1;
    int64_t *codes = output.buf;
    Rolling word = {0};
    Py_ssize_t next = k - 1, index = 0;
    Py_BEGIN_ALLOW_THREADS
    for (Py_ssize_t i = 0; i < length; i++) {
        int64_t code = advance(&word, sequence[i], k, mask);
        if (i == next) {
            codes[index++] = code;
            next += step;
        }
    }
    Py_END_ALLOW_THREADS
    PyBuffer_Release(&output);
    Py_RETURN_NONE;
}

static PyObject *encode_sampled(PyObject *self, PyObject *args) {
    const unsigned char *sequence;
    Py_ssize_t length, rate;
    int k;
    if (!PyArg_ParseTuple(args, "y#in", &sequence, &length, &k, &rate)) return NULL;
    if (k < 1 || k > 31 || rate < 1 || (rate & (rate - 1)))
        return PyErr_Format(PyExc_ValueError, "Invalid k or sampling rate");
    if (length > PY_SSIZE_T_MAX / 8) return PyErr_NoMemory();
    const uint64_t mask = (UINT64_C(1) << (2 * k)) - 1;
    const int shift = k > 3 ? k - 3 : 1;
    Rolling word = {0};
    Py_ssize_t capacity = length / rate, count = 0;
    PyObject *result = PyByteArray_FromStringAndSize(NULL, capacity * 8);
    if (!result) return NULL;
    int64_t *out = (int64_t *)PyByteArray_AS_STRING(result);
    Py_BEGIN_ALLOW_THREADS
    for (Py_ssize_t i = 0; i < length; ++i) {
        int64_t code = advance(&word, sequence[i], k, mask);
        if (code < 0) continue;
        uint64_t h = (uint64_t)code;
        h = ((h ^ (h >> k)) * UINT64_C(0x2C1B3C6D)) & mask;
        h = ((h ^ (h >> shift)) * UINT64_C(0x297A2D39)) & mask;
        if ((h ^ (h >> k)) & (rate - 1)) continue;
        /* Tandem repeats can retain far more words than the nominal rate. */
        if (count == capacity) {
            capacity = Py_MIN(length, 2 * capacity + 16);
            Py_BLOCK_THREADS
            if (PyByteArray_Resize(result, capacity * 8) < 0) {
                Py_DECREF(result);
                return NULL;
            }
            out = (int64_t *)PyByteArray_AS_STRING(result);
            Py_UNBLOCK_THREADS
        }
        out[count++] = code;
    }
    Py_END_ALLOW_THREADS
    if (PyByteArray_Resize(result, count * 8) < 0) {
        Py_DECREF(result);
        return NULL;
    }
    return result;
}

/* Chained buckets point into a ring of the last max_lag positions. An
 * expired link ends the search before its slot can be reused. */
typedef struct {
    int64_t code;
    Py_ssize_t previous;
} Occurrence;

static PyObject *lag_histogram(PyObject *self, PyObject *args) {
    const unsigned char *sequence;
    Py_ssize_t length;
    int k, min_lag, max_lag;
    if (!PyArg_ParseTuple(args, "y#iii", &sequence, &length, &k, &min_lag, &max_lag))
        return NULL;
    if (k < 1 || k > 31 || min_lag < 0 || max_lag < min_lag)
        return PyErr_Format(PyExc_ValueError, "Invalid k or lag range");
    Py_ssize_t size = (Py_ssize_t)max_lag + 1;
    if (size > PY_SSIZE_T_MAX / (Py_ssize_t)sizeof(Occurrence)) return PyErr_NoMemory();
    PyObject *result = PyByteArray_FromStringAndSize(NULL, size * 8);
    if (!result) return NULL;
    int64_t *counts = (int64_t *)PyByteArray_AS_STRING(result);
    memset(counts, 0, size * 8);
    const uint64_t mask = (UINT64_C(1) << (2 * k)) - 1;
    size_t buckets = 1;
    while (buckets < 2 * (size_t)size) buckets <<= 1;
    Py_ssize_t *heads = PyMem_Calloc(buckets, sizeof(*heads));
    Occurrence *ring = PyMem_Malloc(size * sizeof(*ring));
    if (!heads || !ring) {
        PyMem_Free(heads);
        PyMem_Free(ring);
        Py_DECREF(result);
        return PyErr_NoMemory();
    }
    Rolling word = {0};
    Py_BEGIN_ALLOW_THREADS
    for (Py_ssize_t i = 1; i <= length; i++) {
        int64_t code = advance(&word, sequence[i - 1], k, mask);
        if (code < 0) continue;
        size_t bucket = (code ^ (code >> k)) & (buckets - 1);
        Py_ssize_t prev = heads[bucket];
        while (prev && i - prev <= max_lag) {
            Occurrence *hit = &ring[prev % size];
            if (hit->code == code) {
                if (i - prev >= min_lag) counts[i - prev]++;
                break;
            }
            prev = hit->previous;
        }
        Occurrence *current = &ring[i % size];
        current->code = code;
        current->previous = heads[bucket];
        heads[bucket] = i;
    }
    Py_END_ALLOW_THREADS
    PyMem_Free(heads);
    PyMem_Free(ring);
    return result;
}

static PyObject *csr_spmm_dense(PyObject *self, PyObject *args) {
    Py_buffer a_data, a_indices, a_indptr, b_data, b_indices, b_indptr, out_buf;
    Py_ssize_t n_rows, n_cols;
    if (!PyArg_ParseTuple(
            args, "y*y*y*y*y*y*nnw*",
            &a_data, &a_indices, &a_indptr,
            &b_data, &b_indices, &b_indptr,
            &n_rows, &n_cols, &out_buf)) {
        return NULL;
    }
    if (!PyBuffer_IsContiguous(&out_buf, 'C') ||
        out_buf.len != n_rows * n_cols * (Py_ssize_t)sizeof(float)) {
        PyBuffer_Release(&a_data);
        PyBuffer_Release(&a_indices);
        PyBuffer_Release(&a_indptr);
        PyBuffer_Release(&b_data);
        PyBuffer_Release(&b_indices);
        PyBuffer_Release(&b_indptr);
        PyBuffer_Release(&out_buf);
        return PyErr_Format(PyExc_ValueError, "Invalid output buffer for csr_spmm_dense");
    }
    const float *ad = (const float *)a_data.buf;
    const int32_t *ai = (const int32_t *)a_indices.buf;
    const int32_t *ap = (const int32_t *)a_indptr.buf;
    const float *bd = (const float *)b_data.buf;
    const int32_t *bi = (const int32_t *)b_indices.buf;
    const int32_t *bp = (const int32_t *)b_indptr.buf;
    float *out = (float *)out_buf.buf;

    Py_BEGIN_ALLOW_THREADS
    memset(out, 0, (size_t)(n_rows * n_cols) * sizeof(float));
    for (Py_ssize_t r = 0; r < n_rows; r++) {
        float *row_out = out + r * n_cols;
        int32_t p_start = ap[r];
        int32_t p_end = ap[r + 1];
        for (int32_t p = p_start; p < p_end; p++) {
            int32_t k = ai[p];
            float aval = ad[p];
            int32_t q_start = bp[k];
            int32_t q_end = bp[k + 1];
            for (int32_t q = q_start; q < q_end; q++) {
                /* Round the float32 product before accumulation, as in SciPy CSR. */
                float product = aval * bd[q];
                row_out[bi[q]] += product;
            }
        }
    }
    Py_END_ALLOW_THREADS

    PyBuffer_Release(&a_data);
    PyBuffer_Release(&a_indices);
    PyBuffer_Release(&a_indptr);
    PyBuffer_Release(&b_data);
    PyBuffer_Release(&b_indices);
    PyBuffer_Release(&b_indptr);
    PyBuffer_Release(&out_buf);
    Py_RETURN_NONE;
}

static PyMethodDef methods[] = {
    {"encode", encode, METH_VARARGS, "Write canonical k-mers into a contiguous int64 buffer."},
    {"encode_sampled", encode_sampled, METH_VARARGS, "Return sampled canonical int64 words."},
    {"lag_histogram", lag_histogram, METH_VARARGS, "Return int64 nearest equal-word lag counts."},
    {"csr_spmm_dense", csr_spmm_dense, METH_VARARGS, "Multiply two float32/int32 CSR matrices into a dense float32 buffer."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_fast_kmer", NULL, -1, methods
};

PyMODINIT_FUNC PyInit__fast_kmer(void) {
    return PyModule_Create(&module);
}
