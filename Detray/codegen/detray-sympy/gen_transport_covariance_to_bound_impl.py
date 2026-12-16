import sys
import sympy

from codegen.sympy_common import name_expr
from codegen.detray_backend import gen_cxx_code
from detray_sympy.output import write_out_file

if __name__ == "__main__":
    if len(sys.argv) > 1:
        output = sys.argv[1]
    else:
        output = None

    # The covariance is symmetric: read only its lower triangle.
    C_sym = sympy.MatrixSymbol("C", 6, 6)
    C = sympy.Matrix(6, 6, lambda i, j: C_sym[max(i, j), min(i, j)])

    J_full = sympy.MatrixSymbol("J_full", 6, 6).as_explicit().as_mutable()
    # Only the time column is trivial. The q/p row is not: energy loss in
    # volume material couples q/p to the other parameters.
    tmp = sympy.eye(6)
    tmp[0:6, 0:5] = J_full[0:6, 0:5]
    J_full = tmp

    input_name_exprs = [name_expr("C", C), name_expr("J_full", J_full)]
    # The transported covariance is symmetric too: compute its lower triangle
    # and mirror it, so that both halves are the same value.
    new_C_full = J_full * C * J_full.T
    new_C = sympy.Matrix(6, 6, lambda i, j: new_C_full[max(i, j), min(i, j)])

    output_name_exprs = [name_expr("new_C", new_C)]
    code = gen_cxx_code(
        "transport_covariance_to_bound_impl",
        input_name_exprs,
        output_name_exprs,
        run_cse=True,
    )

    write_out_file(code, output)
