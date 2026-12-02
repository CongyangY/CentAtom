#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>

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

static PyMethodDef methods[] = {
    {"encode", encode, METH_VARARGS, "Write canonical k-mers into a contiguous int64 buffer."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_fast_kmer", NULL, -1, methods
};

PyMODINIT_FUNC PyInit__fast_kmer(void) {
    return PyModule_Create(&module);
}
