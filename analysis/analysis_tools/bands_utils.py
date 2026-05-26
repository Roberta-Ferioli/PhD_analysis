import ROOT
import ctypes


# =========================
# ROOT GETTER
# =========================
def get_obj(f, name):

    obj = f.Get(name)

    if not obj:
        raise RuntimeError(
            f"Object '{name}' not found in file {f.GetName()}"
        )

    return obj


# =========================
# BAND -> TGraphErrors
# =========================
def band_to_graph_errors(obj_min, obj_max, g_data):

    n = g_data.GetN()

    g_model = ROOT.TGraphErrors(n)

    for i in range(n):

        x = ctypes.c_double(0.0)
        y = ctypes.c_double(0.0)

        g_data.GetPoint(i, x, y)

        x_val = float(x.value)

        ymin = obj_min.Eval(x_val)
        ymax = obj_max.Eval(x_val)

        ymid = 0.5 * (ymin + ymax)
        err = 0.5 * abs(ymax - ymin)

        g_model.SetPoint(i, x_val, ymid)
        g_model.SetPointError(i, 0, err)

    return g_model


# =========================
# CHI2
# =========================
def compute_chi2(g_data, g_model):

    n = g_data.GetN()

    chi2 = 0.0

    for i in range(n):

        x = ctypes.c_double(0.0)

        yd = ctypes.c_double(0.0)
        ym = ctypes.c_double(0.0)

        g_data.GetPoint(i, x, yd)
        g_model.GetPoint(i, x, ym)

        err_data = g_data.GetErrorY(i)
        err_model = g_model.GetErrorY(i)

        sigma2 = err_data**2 + err_model**2

        if sigma2 <= 0:
            continue

        chi2 += (yd.value - ym.value)**2 / sigma2

    return chi2


# =========================
# F TEST
# =========================
def f_test(chi2_1, chi2_2, ndof_1, ndof_2):

    if ndof_1 == ndof_2:
        raise RuntimeError("ndof_1 and ndof_2 cannot be equal")

    numerator = (chi2_1 - chi2_2) / abs(ndof_1 - ndof_2)
    denominator = chi2_2 / ndof_2

    if denominator == 0:
        raise RuntimeError("Invalid denominator in F-test")

    F = numerator / denominator

    return F


# =========================
# PULL GRAPH
# =========================
def make_pull_graph(g_data, g_model):

    n = g_data.GetN()

    g_pull = ROOT.TGraph(n)

    for i in range(n):

        x = ctypes.c_double(0.0)

        yd = ctypes.c_double(0.0)
        ym = ctypes.c_double(0.0)

        g_data.GetPoint(i, x, yd)
        g_model.GetPoint(i, x, ym)

        err_data = g_data.GetErrorY(i)
        err_model = g_model.GetErrorY(i)

        sigma = (err_data**2 + err_model**2) ** 0.5

        if sigma > 0:
            pull = (yd.value - ym.value) / sigma
        else:
            pull = 0.0

        g_pull.SetPoint(i, x.value, pull)

    return g_pull


# =========================
# PULL RMS
# =========================
def compute_pull_rms(g_pull):

    n = g_pull.GetN()

    values = []

    for i in range(n):

        x = ctypes.c_double(0.0)
        y = ctypes.c_double(0.0)

        g_pull.GetPoint(i, x, y)

        values.append(y.value)

    mean = sum(values) / len(values)

    rms = (
        sum((v - mean)**2 for v in values) / len(values)
    ) ** 0.5

    return mean, rms