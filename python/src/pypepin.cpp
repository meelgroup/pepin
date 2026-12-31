/*
 Copyright (c) 2026, Mate Soos. All rights reserved.

 Permission is hereby granted, free of charge, to any person obtaining a copy
 of this software and associated documentation files (the "Software"), to deal
 in the Software without restriction, including without limitation the rights
 to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 copies of the Software, and to permit persons to whom the Software is
 furnished to do so, subject to the following conditions:

 The above copyright notice and this permission notice shall be included in
 all copies or substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 THE SOFTWARE.
 */

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <pepin.h>

#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#ifndef PYPEPIN_VERSION
#define PYPEPIN_VERSION "0.0.0"
#endif

using PepinNS::Lit;
using PepinNS::Pepin;
using PepinNS::RepresentationType;

// Same limit as the DIMACS parser
static constexpr long long MAX_VARS = (1LL << 28) - 1;

static PyObject* fraction_type = nullptr;

struct Counter {
    PyObject_HEAD
    Pepin* pepin;
    uint32_t nvars;
    uint64_t num_cubes;
    double epsilon;
    double delta;
    uint32_t seed;
    std::vector<bool>* weight_given;
};

// The library exits on bad input, so everything is checked here first

static bool var_from_py(PyObject* item, uint32_t nvars, long long& val) {
    PyObject* index = PyNumber_Index(item);
    if (!index) return false;
    int overflow = 0;
    val = PyLong_AsLongLongAndOverflow(index, &overflow);
    Py_DECREF(index);
    if (val == -1 && PyErr_Occurred()) return false;
    if (overflow || val == 0 || val > (long long)nvars || val < -(long long)nvars) {
        if (!overflow && val == 0)
            PyErr_SetString(PyExc_ValueError, "literals must be nonzero integers");
        else
            PyErr_Format(PyExc_ValueError, "literal %R is out of range, the counter has %u variables",
                         item, nvars);
        return false;
    }
    return true;
}

static PyObject* fraction_from_mpq(const mpq_t q) {
    std::unique_ptr<char, void (*)(void*)> num(mpz_get_str(nullptr, 10, mpq_numref(q)), free);
    std::unique_ptr<char, void (*)(void*)> den(mpz_get_str(nullptr, 10, mpq_denref(q)), free);
    PyObject* n = PyLong_FromString(num.get(), nullptr, 10);
    PyObject* d = n ? PyLong_FromString(den.get(), nullptr, 10) : nullptr;
    PyObject* res = d ? PyObject_CallFunctionObjArgs(fraction_type, n, d, nullptr) : nullptr;
    Py_XDECREF(n);
    Py_XDECREF(d);
    return res;
}

static bool get_u32(PyObject* obj, const char* attr, uint64_t& out) {
    PyObject* v = PyObject_GetAttrString(obj, attr);
    if (!v) return false;
    int overflow = 0;
    const long long x = PyLong_AsLongLongAndOverflow(v, &overflow);
    Py_DECREF(v);
    if (x == -1 && PyErr_Occurred()) return false;
    if (overflow || x < 0 || x > (long long)std::numeric_limits<uint32_t>::max()) {
        PyErr_SetString(PyExc_ValueError, "weight must be in [0, 1], with a denominator below 2^32");
        return false;
    }
    out = (uint64_t)x;
    return true;
}

// int, Fraction, a decimal or fraction string, or a float (taken by its decimal form: 0.3 is 3/10)
static bool weight_from_py(PyObject* obj, uint64_t& num, uint64_t& den) {
    PyObject* frac;
    if (PyTuple_Check(obj)) {
        PyObject *n, *d;
        if (!PyArg_ParseTuple(obj, "OO;weight tuple must be (numerator, denominator)", &n, &d)) return false;
        PyObject* ns = PyNumber_Index(n);
        PyObject* ds = ns ? PyNumber_Index(d) : nullptr;
        bool ok = ds != nullptr;
        if (ok) {
            int o1 = 0, o2 = 0;
            const long long a = PyLong_AsLongLongAndOverflow(ns, &o1);
            const long long b = PyLong_AsLongLongAndOverflow(ds, &o2);
            ok = !PyErr_Occurred();
            if (ok && (o1 || o2 || a < 0 || b <= 0 || a > b || b > (long long)std::numeric_limits<uint32_t>::max())) {
                PyErr_SetString(PyExc_ValueError, "weight must be in [0, 1], with a denominator below 2^32");
                ok = false;
            }
            num = (uint64_t)a;
            den = (uint64_t)b;
        }
        Py_XDECREF(ns);
        Py_XDECREF(ds);
        return ok;
    } else if (PyFloat_Check(obj)) {
        const double d = PyFloat_AsDouble(obj);
        if (!std::isfinite(d)) {
            PyErr_SetString(PyExc_ValueError, "weight must be finite");
            return false;
        }
        PyObject* s = PyObject_Repr(obj);
        if (!s) return false;
        frac = PyObject_CallFunctionObjArgs(fraction_type, s, nullptr);
        Py_DECREF(s);
    } else if (PyUnicode_Check(obj) || PyLong_Check(obj)) {
        frac = PyObject_CallFunctionObjArgs(fraction_type, obj, nullptr);
    } else if (PyObject_HasAttrString(obj, "numerator") && PyObject_HasAttrString(obj, "denominator")) {
        Py_INCREF(obj);
        frac = obj;
    } else {
        PyErr_Format(PyExc_TypeError, "weight must be a Fraction, int, float, str or (num, den), not %s",
                     Py_TYPE(obj)->tp_name);
        return false;
    }
    if (!frac) return false;
    const bool ok = get_u32(frac, "numerator", num) && get_u32(frac, "denominator", den);
    Py_DECREF(frac);
    if (!ok) return false;
    if (num > den || den == 0) {
        PyErr_SetString(PyExc_ValueError, "weight must be in [0, 1]");
        return false;
    }
    return true;
}

static int counter_init(Counter* self, PyObject* args, PyObject* kwds) {
    static const char* kwlist[] = {"nvars", "epsilon", "delta", "seed", "representation", "verbosity", nullptr};
    long long nvars;
    double epsilon = 0.5;
    double delta = 0.36;
    unsigned long long seed = 1;
    const char* repr = "auto";
    int verbosity = 0;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "L|ddKsi", (char**)kwlist,
                                     &nvars, &epsilon, &delta, &seed, &repr, &verbosity))
        return -1;
    if (self->pepin) {
        PyErr_SetString(PyExc_RuntimeError, "Counter is already initialized");
        return -1;
    }
    if (nvars < 0 || nvars > MAX_VARS) {
        PyErr_Format(PyExc_ValueError, "nvars must be in [0, %lld]", MAX_VARS);
        return -1;
    }
    if (!(epsilon > 0) || !std::isfinite(epsilon)) {
        PyErr_SetString(PyExc_ValueError, "epsilon must be > 0");
        return -1;
    }
    if (!(delta > 0 && delta < 1)) {
        PyErr_SetString(PyExc_ValueError, "delta must be in (0, 1)");
        return -1;
    }
    if (seed > std::numeric_limits<uint32_t>::max()) {
        PyErr_SetString(PyExc_ValueError, "seed must be below 2^32");
        return -1;
    }
    if (verbosity < 0) {
        PyErr_SetString(PyExc_ValueError, "verbosity must be >= 0");
        return -1;
    }
    RepresentationType rt;
    if (!strcmp(repr, "auto")) rt = RepresentationType::AUTO;
    else if (!strcmp(repr, "dense")) rt = RepresentationType::DENSE;
    else if (!strcmp(repr, "hash")) rt = RepresentationType::HASH;
    else {
        PyErr_SetString(PyExc_ValueError, "representation must be 'auto', 'dense' or 'hash'");
        return -1;
    }
    try {
        self->pepin = new Pepin(epsilon, delta, (uint32_t)seed, (uint32_t)verbosity, rt);
        self->pepin->new_vars((uint32_t)nvars);
        self->weight_given = new std::vector<bool>(nvars, false);
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
        return -1;
    }
    self->nvars = (uint32_t)nvars;
    self->num_cubes = 0;
    self->epsilon = epsilon;
    self->delta = delta;
    self->seed = (uint32_t)seed;
    return 0;
}

static void counter_dealloc(Counter* self) {
    delete self->pepin;
    delete self->weight_given;
    Py_TYPE(self)->tp_free((PyObject*)self);
}

static bool ready(Counter* self) {
    if (self->pepin) return true;
    PyErr_SetString(PyExc_RuntimeError, "Counter.__init__ was not called");
    return false;
}

static PyObject* counter_set_weight(Counter* self, PyObject* args) {
    PyObject *lit_obj, *w_obj;
    if (!ready(self) || !PyArg_ParseTuple(args, "OO", &lit_obj, &w_obj)) return nullptr;
    if (self->num_cubes) {
        PyErr_SetString(PyExc_RuntimeError, "weights must be set before the first cube");
        return nullptr;
    }
    long long lit;
    uint64_t num, den;
    if (!var_from_py(lit_obj, self->nvars, lit) || !weight_from_py(w_obj, num, den)) return nullptr;
    const uint32_t var = (uint32_t)(lit < 0 ? -lit : lit) - 1;
    if ((*self->weight_given)[var]) {
        PyErr_Format(PyExc_ValueError, "the weight of variable %u is already set", var + 1);
        return nullptr;
    }
    (*self->weight_given)[var] = true;
    if (lit < 0) num = den - num;
    self->pepin->set_var_weight(var, (uint32_t)num, (uint32_t)den);
    Py_RETURN_NONE;
}

static bool add_one(Counter* self, PyObject* cube, std::vector<Lit>& lits) {
    lits.clear();
    PyObject* iter = PyObject_GetIter(cube);
    if (!iter) return false;
    while (PyObject* item = PyIter_Next(iter)) {
        long long lit;
        const bool ok = var_from_py(item, self->nvars, lit);
        Py_DECREF(item);
        if (!ok) { Py_DECREF(iter); return false; }
        lits.push_back(Lit((uint32_t)(lit < 0 ? -lit : lit) - 1, lit < 0));
    }
    Py_DECREF(iter);
    if (PyErr_Occurred()) return false;
    self->pepin->add_clause(lits);
    self->num_cubes++;
    return true;
}

static PyObject* counter_add_cube(Counter* self, PyObject* cube) {
    if (!ready(self)) return nullptr;
    std::vector<Lit> lits;
    if (!add_one(self, cube, lits)) return nullptr;
    Py_RETURN_NONE;
}

static PyObject* counter_add_cubes(Counter* self, PyObject* cubes) {
    if (!ready(self)) return nullptr;
    PyObject* iter = PyObject_GetIter(cubes);
    if (!iter) return nullptr;
    std::vector<Lit> lits;
    while (PyObject* cube = PyIter_Next(iter)) {
        const bool ok = add_one(self, cube, lits);
        Py_DECREF(cube);
        if (!ok) { Py_DECREF(iter); return nullptr; }
    }
    Py_DECREF(iter);
    if (PyErr_Occurred()) return nullptr;
    Py_RETURN_NONE;
}

static PyObject* counter_estimate(Counter* self, PyObject*) {
    if (!ready(self)) return nullptr;
    return fraction_from_mpq(*self->pepin->get_appx_weighted_sol());
}

static PyObject* counter_count(Counter* self, PyObject*) {
    if (!ready(self)) return nullptr;
    mpq_t q;
    mpq_init(q);
    mpq_mul_2exp(q, *self->pepin->get_appx_weighted_sol(), self->nvars);
    PyObject* res = fraction_from_mpq(q);
    mpq_clear(q);
    return res;
}

static PyObject* get_nvars(Counter* self, void*) { return PyLong_FromUnsignedLong(self->nvars); }
static PyObject* get_num_cubes(Counter* self, void*) { return PyLong_FromUnsignedLongLong(self->num_cubes); }
static PyObject* get_epsilon(Counter* self, void*) { return PyFloat_FromDouble(self->epsilon); }
static PyObject* get_delta(Counter* self, void*) { return PyFloat_FromDouble(self->delta); }
static PyObject* get_seed(Counter* self, void*) { return PyLong_FromUnsignedLong(self->seed); }

static PyMethodDef counter_methods[] = {
    {"set_weight", (PyCFunction)counter_set_weight, METH_VARARGS,
     "set_weight(lit, weight)\n--\n\n"
     "Set the probability that literal lit (1-based, negative for a negated variable) is true:\n"
     "a Fraction, int, str ('1/3', '0.3'), float (taken by its decimal form) or a (num, den)\n"
     "tuple, kept unreduced like 'w lit num/den' in a file. Only before the first cube, once\n"
     "per variable. Unset variables have weight 1/2."},
    {"add_cube", (PyCFunction)counter_add_cube, METH_O,
     "add_cube(lits)\n--\n\nAdd a cube: a conjunction of nonzero, 1-based literals."},
    {"add_cubes", (PyCFunction)counter_add_cubes, METH_O,
     "add_cubes(cubes)\n--\n\nAdd every cube of an iterable of cubes."},
    {"estimate", (PyCFunction)counter_estimate, METH_NOARGS,
     "estimate()\n--\n\n"
     "The estimated probability that an assignment, drawn by the weights, satisfies the cubes\n"
     "added so far, as a Fraction. It is within (1 +- epsilon) of the truth, except with\n"
     "probability at most delta. Can be called after any cube."},
    {"count", (PyCFunction)counter_count, METH_NOARGS,
     "count()\n--\n\nestimate() * 2**nvars: without weights, the estimated number of solutions."},
    {nullptr, nullptr, 0, nullptr}
};

static PyGetSetDef counter_getset[] = {
    {"nvars", (getter)get_nvars, nullptr, "number of variables", nullptr},
    {"num_cubes", (getter)get_num_cubes, nullptr, "number of cubes added", nullptr},
    {"epsilon", (getter)get_epsilon, nullptr, "tolerance", nullptr},
    {"delta", (getter)get_delta, nullptr, "confidence: the guarantee fails with probability at most delta", nullptr},
    {"seed", (getter)get_seed, nullptr, "random seed", nullptr},
    {nullptr, nullptr, nullptr, nullptr, nullptr}
};

static PyTypeObject counter_type = {
    PyVarObject_HEAD_INIT(nullptr, 0)
    "pypepin.Counter",                      // tp_name
    sizeof(Counter),                        // tp_basicsize
};

static PyModuleDef module_def = {
    PyModuleDef_HEAD_INIT, "pypepin",
    "Pepin, a streaming approximate DNF counter with an (epsilon, delta) guarantee.",
    -1, nullptr, nullptr, nullptr, nullptr, nullptr
};

PyMODINIT_FUNC PyInit_pypepin(void) {
    counter_type.tp_dealloc = (destructor)counter_dealloc;
    counter_type.tp_flags = Py_TPFLAGS_DEFAULT;
    counter_type.tp_doc =
        "Counter(nvars, epsilon=0.5, delta=0.36, seed=1, representation='auto', verbosity=0)\n--\n\n"
        "Streaming approximate DNF counter over variables 1..nvars. representation is 'auto',\n"
        "'dense' or 'hash'; the same seed and representation give the same result as the pepin\n"
        "binary.";
    counter_type.tp_methods = counter_methods;
    counter_type.tp_getset = counter_getset;
    counter_type.tp_init = (initproc)counter_init;
    counter_type.tp_new = PyType_GenericNew;
    if (PyType_Ready(&counter_type) < 0) return nullptr;

    PyObject* fractions = PyImport_ImportModule("fractions");
    if (!fractions) return nullptr;
    fraction_type = PyObject_GetAttrString(fractions, "Fraction");
    Py_DECREF(fractions);
    if (!fraction_type) return nullptr;

    PyObject* m = PyModule_Create(&module_def);
    if (!m) return nullptr;
    Py_INCREF(&counter_type);
    if (PyModule_AddObject(m, "Counter", (PyObject*)&counter_type) < 0
        || PyModule_AddStringConstant(m, "__version__", PYPEPIN_VERSION) < 0
        || PyModule_AddStringConstant(m, "git_sha1", Pepin::get_version_sha1()) < 0) {
        Py_DECREF(&counter_type);
        Py_DECREF(m);
        return nullptr;
    }
    return m;
}
