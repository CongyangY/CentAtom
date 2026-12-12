#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>
#include <string.h>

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
    const unsigned shift = 2 * (k - 1);
    unsigned char base[256] = {0};
    base[(unsigned char)'A'] = 1;
    base[(unsigned char)'a'] = 1;
    base[(unsigned char)'C'] = 2;
    base[(unsigned char)'c'] = 2;
    base[(unsigned char)'G'] = 3;
    base[(unsigned char)'g'] = 3;
    base[(unsigned char)'T'] = 4;
    base[(unsigned char)'t'] = 4;
    int64_t *codes = output.buf;
    uint64_t forward = 0, reverse = 0;
    int valid = 0;
    Py_ssize_t next = k - 1, index = 0;
    Py_BEGIN_ALLOW_THREADS
    for (Py_ssize_t i = 0; i < length; i++) {
        const unsigned value = base[sequence[i]];
        if (value) {
            forward = ((forward << 2) | (value - 1)) & mask;
            reverse = (reverse >> 2) | ((uint64_t)(4 - value) << shift);
            if (valid < k) valid++;
        } else {
            forward = reverse = 0;
            valid = 0;
        }
        if (i == next) {
            codes[index++] = valid < k ? -1 : (int64_t)(forward < reverse ? forward : reverse);
            next += step;
        }
    }
    Py_END_ALLOW_THREADS
    PyBuffer_Release(&output);
    Py_RETURN_NONE;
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
    {"csr_spmm_dense", csr_spmm_dense, METH_VARARGS, "Multiply two float32/int32 CSR matrices into a dense float32 buffer."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_fast_kmer", NULL, -1, methods
};

PyMODINIT_FUNC PyInit__fast_kmer(void) {
    return PyModule_Create(&module);
}
