#!/usr/bin/env python3
"""Manufactured contracts for the QuanBO-CYL solver selector and pole gate."""

from __future__ import annotations

from pathlib import Path
import cmath
import math
import re


ROOT = Path(__file__).resolve().parent

_B_FIRST = (
    complex(-0.017340112270401, -0.046306439626294),
    complex(-0.739917811220052, 0.839518284620274),
    complex(5.840632105105495, 0.953602751322040),
    complex(-5.583374181615043, -11.208550459628098),
)
_C_FIRST = (
    complex(2.237687725134293, -1.625941024120362),
    complex(1.465234091939142, -1.789620299603315),
    complex(0.839253966367922, -1.891995211531426),
    complex(0.273936218055381, -1.941787037576095),
)
JPOLE_B = _B_FIRST + tuple(value.conjugate() for value in _B_FIRST)
JPOLE_C = _C_FIRST + tuple(-value.conjugate() for value in _C_FIRST)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def check_selector_contract() -> None:
    variables = (ROOT / "hypic.f90").read_text(encoding="utf-8")
    fdfd = (ROOT / "fun_fdfd.f90").read_text(encoding="utf-8")
    quanbo = (ROOT / "fun_quanbo_cyl.f90").read_text(encoding="utf-8")

    require(
        re.search(r"integer\*4\s*::\s*solverType\s*=\s*0", variables, re.I),
        "solverType must default to the legacy FDFD algorithm",
    )
    require(
        re.search(r"namelist\s*/fdfdConfig/[\s\S]*?solverType", fdfd, re.I),
        "solverType is not exposed through fdfdConfig",
    )
    require(
        re.search(r"integer\*4\s*::\s*quanboFullAccess\s*=\s*0", variables, re.I),
        "quanboFullAccess must be explicit and fail-closed by default",
    )
    require(
        re.search(r"namelist\s*/fdfdConfig/[\s\S]*?quanboFullAccess", fdfd, re.I),
        "quanboFullAccess is not exposed through fdfdConfig",
    )
    for token in (
        "quanboPmlCells",
        "quanboPmlMaxThickness",
        "quanboPmlEffectiveCells",
        "quanboPmlOrder",
        "quanboPmlStrength",
    ):
        require(token in variables and token in fdfd, f"PML control is missing {token}")
    require(
        re.search(
            r"quanboPmlEffectiveCells\s*=\s*min\s*\(\s*"
            r"quanboPmlCells\s*,\s*thickness_limited_cells\s*\)",
            fdfd,
            re.I,
        ),
        "PML cell count is no longer capped by a grid-invariant physical thickness",
    )
    require(
        re.search(r"integer\*4\s*::\s*iswitch_kinetic_Eminus\s*=\s*0", variables, re.I),
        "kinetic Eminus must be backward-compatible and default to zero",
    )
    require(
        re.search(r"namelist\s*/fdfdConfig/[\s\S]*?iswitch_kinetic_Eminus", fdfd, re.I),
        "iswitch_kinetic_Eminus is not exposed through fdfdConfig",
    )
    require(
        re.search(r"integer\*4\s*::\s*iswitch_electron_landau\s*=\s*0", variables, re.I),
        "electron Landau closure must default to the cold parallel response",
    )
    require(
        re.search(r"namelist\s*/fdfdConfig/[\s\S]*?iswitch_electron_landau", fdfd, re.I),
        "iswitch_electron_landau is not exposed through fdfdConfig",
    )
    require(
        re.search(
            r"integer\*4\s*::\s*quanboRequireStatisticalIonClosure\s*=\s*0",
            variables,
            re.I,
        ),
        "the required PIC ion closure must be opt-in and default to zero",
    )
    require(
        re.search(
            r"namelist\s*/fdfdConfig/[\s\S]*?quanboRequireStatisticalIonClosure",
            fdfd,
            re.I,
        ),
        "quanboRequireStatisticalIonClosure is not exposed through fdfdConfig",
    )
    require(
        re.search(r"case\s*\(\s*0\s*\)[\s\S]*?call\s+maxwell_FDFD", quanbo, re.I),
        "solverType=0 no longer dispatches to the historical FDFD solver",
    )
    require(
        re.search(r"case\s*\(\s*1\s*\)[\s\S]*?call\s+maxwell_quanbo_cyl", quanbo, re.I),
        "solverType=1 does not dispatch to QuanBO-CYL",
    )
    require(
        "quanboPhysicsLevel<0 .or. quanboPhysicsLevel>3" in fdfd,
        "unvalidated kinetic levels above Level 3 are not fail-closed",
    )
    require(
        re.search(r"integer\*4\s*::\s*quanboColdLimitTest\s*=\s*0", variables, re.I),
        "the development-only cold-limit test must default to zero",
    )
    require(
        re.search(r"namelist\s*/fdfdConfig/[\s\S]*?quanboColdLimitTest", fdfd, re.I),
        "quanboColdLimitTest is not exposed through fdfdConfig",
    )
    require(
        "cold-limit test requires dev-only Level 3 without PIC closure" in fdfd,
        "the cold-limit test is not gated to a field-only Level-3 solve",
    )
    for token in (
        "full_access accepts ion detuning extrapolation",
        "full_access accepts ion kappa-band extrapolation",
        "if(quanboFullAccess/=1)error stop 148",
        "if(quanboFullAccess/=1)error stop 150",
        "detuning_outside_fit kappa_outside_fit",
    ):
        require(token in quanbo, f"full_access audit contract is missing {token}")
    require(
        re.search(
            r"requested_dielectric\s*=\s*iswitch_dielectric[\s\S]*?"
            r"iswitch_dielectric\s*=\s*1[\s\S]*?call\s+maxwell_FDFD[\s\S]*?"
            r"iswitch_dielectric\s*=\s*requested_dielectric",
            quanbo,
            re.I,
        ),
        "Level 0 must restore the user's dielectric selector after its cold solve",
    )
    require(
        re.search(
            r"requested_z_boundary\s*=\s*switch_z_boundary[\s\S]*?"
            r"switch_z_boundary\s*=\s*1[\s\S]*?call\s+maxwell_FDFD[\s\S]*?"
            r"switch_z_boundary\s*=\s*requested_z_boundary",
            quanbo,
            re.I,
        ),
        "QuanBO-CYL must restore the user's axial boundary selector",
    )
    require(
        re.search(r"case\s*\(\s*1\s*\)[\s\S]*?call\s+maxwell_quanbo_cyl_level1", quanbo, re.I),
        "Level 1 is not dispatched to the monolithic auxiliary-field solve",
    )
    for token in (
        "quanbo_read_fit_file",
        "quanbo_validate_level1_background",
        "quanbo_assemble_level1_matrix",
        "quanbo_apply_level1_current_and_power",
        "kappa_grid*pml_q_node*(pml_q_lower+pml_q_upper)",
        "compact response failed runtime accuracy/passivity audit",
        "fit failed the k_parallel=0 cold-limit audit",
        "quanbo_assemble_level2_matrix",
        "quanbo_level2_kappa_stencil",
        "Level-2 response bank failed runtime accuracy/passivity audit",
    ):
        require(token in quanbo, f"Level-1 implementation is missing {token}")

    initializer = (ROOT / "fun_ini.f90").read_text(encoding="utf-8")
    resource_gate = (ROOT / "get_nml_resource_hashes.ps1").read_text(encoding="utf-8")
    require(
        initializer.index("call fdfd_ini")
        < initializer.index("call load_and_validate_build_provenance"),
        "the solver selector is read too late to provenance-gate the fit file",
    )
    for token in ("HYPIC_QUANBO_FIT_SHA256", "quanbo_fit_resource_sha256"):
        require(token in initializer, f"fit provenance is missing {token}")
    require(
        "HYPIC_QUANBO_FIT_SHA256" in resource_gate,
        "the launch preflight does not hash the Level-1 fit resource",
    )
    for token in (
        "HYPIC_QUANBO_ELECTRON_FIT_SHA256",
        "quanbo_electron_fit_resource_sha256",
    ):
        require(token in initializer, f"electron-fit provenance is missing {token}")
    require(
        "HYPIC_QUANBO_ELECTRON_FIT_SHA256" in resource_gate,
        "the launch preflight does not hash the electron Landau fit resource",
    )


def check_jpole_pair_algebra_and_causality_gate() -> None:
    # The Ronnmark/PDRK moments are a useful implementation checksum.
    require(abs(sum(JPOLE_B) + 1.0) < 5.0e-14, "bad J=8 sum(b) moment")
    require(
        abs(sum(b * c for b, c in zip(JPOLE_B, JPOLE_C))) < 5.0e-14,
        "bad J=8 sum(b*c) moment",
    )
    require(
        abs(sum(b * c * c for b, c in zip(JPOLE_B, JPOLE_C)) + 0.5) < 5.0e-13,
        "bad J=8 sum(b*c*c) moment",
    )

    d = 1.0 + 0.0j
    thermal_k = 0.5
    direct = sum(b / (d - c * thermal_k) for b, c in zip(JPOLE_B, JPOLE_C))
    reverse = sum(b / (d + c * thermal_k) for b, c in zip(JPOLE_B, JPOLE_C))

    # For the standard upper-half-plane rational approximation the two signs
    # are conjugates, so their imaginary (absorptive) parts have opposite
    # signs.  A no-flow Maxwellian needs the same physical damping for +/-k.
    # This regression deliberately records why the raw paired formula must not
    # be enabled as a bidirectional production closure.
    require(abs(reverse - direct.conjugate()) < 5.0e-14, "unexpected pole-pair symmetry")
    require(abs(direct.imag) > 1.0e-3, "causality witness is too close to zero")
    require(direct.imag * reverse.imag < 0.0, "raw pair no longer exposes opposite damping")

    # Check the quadratic reduction itself independently of the branch
    # problem.  This algebra is useful after a response has passed the causal
    # two-sided fit gate; the gate, not the reduction, is the missing physics.
    pole = JPOLE_C[1]
    residue = JPOLE_B[1]
    flow = 0.17
    thermal_speed = 0.63
    frequency_shift = complex(1.4, 0.03)
    a_plus = flow + pole * thermal_speed
    a_minus = flow - pole.conjugate() * thermal_speed
    q0 = frequency_shift * frequency_shift
    q1 = -frequency_shift * (a_plus + a_minus)
    q2 = a_plus * a_minus
    r0 = frequency_shift * (residue + residue.conjugate())
    r1 = -(residue * a_minus + residue.conjugate() * a_plus)
    for k_parallel in (-1.3, -0.2, 0.0, 0.4, 1.1):
        first_order_pair = (
            residue / (frequency_shift - a_plus * k_parallel)
            + residue.conjugate() / (frequency_shift - a_minus * k_parallel)
        )
        quadratic_pair = (r0 + r1 * k_parallel) / (
            q0 + q1 * k_parallel + q2 * k_parallel * k_parallel
        )
        require(
            abs(first_order_pair - quadratic_pair)
            <= 2.0e-13 * max(1.0, abs(first_order_pair)),
            "paired-pole quadratic reduction is algebraically inconsistent",
        )


def check_even_physical_branch_contract() -> None:
    # The exact real-axis imaginary part is enough to test passivity and the
    # |k| branch without importing the longer dielectric reference checker.
    detuning = 1.0
    for magnitude in (0.05, 0.2, 0.5, 1.0, 3.0):
        zeta = detuning / magnitude
        positive_imaginary = math.sqrt(math.pi) * math.exp(-(zeta * zeta)) / magnitude
        negative_imaginary = math.sqrt(math.pi) * math.exp(-(zeta * zeta)) / abs(-magnitude)
        require(positive_imaginary >= 0.0, "physical +k branch is active")
        require(negative_imaginary >= 0.0, "physical -k branch is active")
        require(
            positive_imaginary == negative_imaginary,
            "no-flow physical branch must be even in k_parallel",
        )

    fitter = (ROOT / "fit_quanbo_response.py").read_text(encoding="utf-8")
    require(
        "np.abs(np.asarray(kappa" in fitter,
        "the fit target no longer constructs the causal |k_parallel| branch",
    )
    for gate in (
        "max_peak_relative_error",
        "relative_passivity_margin",
        "relative_pole_distance",
        "bidirectional_relative_error",
    ):
        require(gate in fitter, f"response fitter is missing the {gate} gate")
    for token in (
        "projected generalized eigenproblem",
        "weights[None, :]",
        "denominator_derivative",
    ):
        require(token in fitter, f"stable AAA partial-fraction conversion is missing {token}")


def check_unified_pml_continuation() -> None:
    # With exp(-i*omega*t), the same s=1+i*sigma damps +z waves in the right
    # layer and -z waves in the left layer.  At sigma=0 both the field and its
    # stretched logarithmic derivative match the physical outgoing wave.
    wave_number = 7.0
    distance = 0.4
    sigma = 3.0
    right = cmath.exp(1.0j * wave_number * (distance + 1.0j * sigma * distance))
    left = cmath.exp(-1.0j * wave_number * (-distance - 1.0j * sigma * distance))
    expected_decay = math.exp(-wave_number * sigma * distance)
    require(abs(abs(right) - expected_decay) < 1.0e-15, "right PML branch grows")
    require(abs(abs(left) - expected_decay) < 1.0e-15, "left PML branch grows")

    fdfd = (ROOT / "fun_fdfd.f90").read_text(encoding="utf-8")
    quanbo = (ROOT / "fun_quanbo_cyl.f90").read_text(encoding="utf-8")
    for token in (
        "quanbo_pml_stretch",
        "pml_q_node*(pml_q_lower+pml_q_upper)",
        "pml_q_upper/dz*(e_m(ir,iz+1,1)-e_m(ir,iz,1))",
        "1quanbo_pml_profile.dat",
        "quanbo_validate_pml_source_support",
        "RF source overlaps the nonphysical QuanBO PML buffer",
    ):
        require(token in fdfd, f"Maxwell PML continuation is missing {token}")
    for token in (
        "quanbo_pml_inverse_stretch",
        "pml_q_face",
        "analytic transpose",
        "far PML truncation",
    ):
        require(token.lower() in quanbo.lower(), f"auxiliary PML is missing {token}")
    require(
        "11.0d0/6.0d0-i*dz*wave_number" not in quanbo,
        "an auxiliary modal-Robin row survived the PML conversion",
    )


def check_level2_parallel_symbol() -> None:
    # The paired forward/backward energy form has the standard nearest-neighbor
    # Laplacian symbol.  Squaring one centered first derivative would instead
    # produce sin(k*dz)^2 and a spurious Nyquist null/checkerboard mode.
    for phase in (1.0e-4, 0.2, 0.9, 2.1, math.pi):
        forward = cmath.exp(1.0j * phase) - 1.0
        backward = 1.0 - cmath.exp(-1.0j * phase)
        energy_symbol = 0.5 * (abs(forward) ** 2 + abs(backward) ** 2)
        reference = 4.0 * math.sin(0.5 * phase) ** 2
        require(
            abs(energy_symbol - reference) <= 2.0e-14 * max(1.0, reference),
            "Level-2 field-line energy form has the wrong homogeneous symbol",
        )
    require(reference > 3.999999999999, "Level-2 parallel operator has a Nyquist null")


def check_level2_uniform_flow_symbol() -> None:
    # A shifted Maxwellian is obtained from the released scaled chart through
    # a=d-u*q, where q=k_parallel*v_t/omega and u=U_parallel/v_t.  This test
    # protects the odd-in-q Doppler term while keeping every auxiliary block
    # second order.
    pole = complex(1.31, -0.07)
    residue = complex(0.18, -0.02)
    direct = complex(-0.085, -0.0015)
    d_value = complex(0.23, 0.02)
    flow_ratio = 4.4
    for q_value in (-0.08, -0.025, 0.0, 0.031, 0.075):
        doppler = d_value - flow_ratio * q_value
        denominator = q_value * q_value - pole * doppler * doppler
        expanded = (
            (1.0 - pole * flow_ratio * flow_ratio) * q_value * q_value
            + 2.0 * pole * flow_ratio * d_value * q_value
            - pole * d_value * d_value
        )
        require(
            abs(denominator - expanded) <= 2.0e-14 * max(1.0, abs(denominator)),
            "flowed auxiliary denominator lost its odd k_parallel term",
        )
        response = doppler * residue / denominator
        if q_value != 0.0:
            reverse_doppler = d_value + flow_ratio * q_value
            reverse = reverse_doppler * residue / (
                q_value * q_value - pole * reverse_doppler * reverse_doppler
            )
            require(
                abs(response - reverse) > 1.0e-7,
                "finite U_parallel did not break the +/-k Doppler symmetry",
            )

    # Runtime represents the flowed direct term D/a by one remote pole.  The
    # selected pole keeps its worst fitted-box contribution below the response
    # bank error while avoiding a dense inverse of a first-order operator.
    remote_pole = 1.0e6
    for q_value in (-0.1, -0.03, 0.02, 0.1):
        doppler = d_value - flow_ratio * q_value
        exact_direct = direct / doppler
        remote_direct = doppler * (-direct * remote_pole) / (
            q_value * q_value - remote_pole * doppler * doppler
        )
        require(
            abs(remote_direct - exact_direct)
            <= 5.0e-5 * max(1.0, abs(exact_direct)),
            "remote-pole realization of the flowed direct term is inaccurate",
        )

    # The optional opposite circular channel uses a separate detuning and
    # source/output spin map.  It is not the negative-k branch of E+.
    omega_ci_over_omega = 0.82
    e_g = complex(0.7, -0.2)
    e_theta = complex(-0.1, 0.5)
    e_plus = (e_g + 1.0j * e_theta) / math.sqrt(2.0)
    e_minus = (e_g - 1.0j * e_theta) / math.sqrt(2.0)
    require(abs(e_plus - e_minus) > 1.0e-3, "Eminus collapsed onto the Eplus channel")
    d_plus = 1.0 - omega_ci_over_omega + 0.02j
    d_minus = 1.0 + omega_ci_over_omega + 0.02j
    require(
        abs(d_minus - d_plus - 2.0 * omega_ci_over_omega) < 1.0e-15,
        "Eminus detuning does not use the n=-1 cyclotron harmonic",
    )

    # In the local (g,h) frame the cold tensor is [[S,-iD],[iD,S]].
    # The source row s_p=(1,p*i)/sqrt(2) and output column s_p^H must
    # project it onto S-p*D.  With J=-i*eps0*omega*chi, the runtime
    # extraction i*J_hh+p*J_gh gives the same eigenvalue.
    s_value = complex(2.1, 0.17)
    d_value_cold = complex(-0.43, 0.09)
    for polarization in (+1, -1):
        source = (1.0 / math.sqrt(2.0), polarization * 1.0j / math.sqrt(2.0))
        output = tuple(value.conjugate() for value in source)
        matrix = (
            (s_value, -1.0j * d_value_cold),
            (1.0j * d_value_cold, s_value),
        )
        projected = sum(
            source[row] * matrix[row][column] * output[column]
            for row in range(2)
            for column in range(2)
        )
        reference = s_value - polarization * d_value_cold
        require(
            abs(projected - reference) < 2.0e-15,
            "circular source/output map projects the wrong cold eigenchannel",
        )
        j_hh = -1.0j * s_value
        j_gh = -d_value_cold
        extracted = 1.0j * j_hh + polarization * j_gh
        require(
            abs(extracted - reference) < 2.0e-15,
            "cold circular susceptibility extraction has the wrong sign",
        )


def check_level2_runtime_contract() -> None:
    variables = (ROOT / "hypic.f90").read_text(encoding="utf-8")
    fdfd = (ROOT / "fun_fdfd.f90").read_text(encoding="utf-8")
    quanbo = (ROOT / "fun_quanbo_cyl.f90").read_text(encoding="utf-8")
    bank_fitter = (ROOT / "fit_quanbo_response_bank.py").read_text(encoding="utf-8")
    electron_fitter = (ROOT / "fit_quanbo_electron_landau.py").read_text(encoding="utf-8")

    for token in (
        "subroutine build_block_preconditioner",
        "subroutine apply_block_preconditioner",
        "phase=12",
        "phase=33",
        "fdfd_relative_residual_max",
        "quanboGmresTolerance",
        "quanbo_audit_level2_parallel_spectrum",
        "quanbo_out_of_band_energy_bound_max",
        "quanbo_level2_signed_k_stencil",
        "quanbo_level2_doppler_stencil",
        "Q_l=Kappa_h^2-P_l*(d-u*K_h)^2",
        "finite-flow Level 2 requires preset or statistical velocity",
        "quanbo_prepare_level2_ion_closure",
        "n_depo(node_ir,node_iz)*node_volume",
        "nu_depo(node_ir,node_iz,6)",
        "t_depo(node_ir,node_iz,1)",
        "quanbo_ion_closure_from_statistics",
        "quanbo_record_ion_closure_history",
        "quanbo_level2_state_channel",
        "1+iswitch_kinetic_Eminus",
        "dble(polarization)*q_mass_i*b_abs/om",
        "dble(polarization)*i*inverse_sqrt_two",
        "quanbo_read_electron_landau_fit_file",
        "quanbo_level2_electron_doppler_stencil",
        "quanbo_apply_level2_electron_current_and_power",
        "quanboElectronCollisionFractionOverride*om",
        "A_e*A_e",
        "G(y)/d",
        "direct_remote_pole=1.0d8",
        "state count must be in [1,128]",
        "interior_node_count",
        "capacity_estimate",
        "right_preconditioning=iswitch_electron_landau==1",
        "Approximate block-LDU inverse",
        "cold_field_csr",
    ):
        require(token in quanbo, f"Level-2 runtime contract is missing {token}")
    require(
        "quanboMaxOutOfBandEnergyFraction=0.6d0" in variables
        and "quanboMaxOutOfBandEnergyFraction=0.6d0" in fdfd,
        "the fitted-band energy gate is not fail-closed by default",
    )
    require(
        re.search(
            r"quanboRequireStatisticalIonClosure==1[\s\S]{0,180}"
            r"quanbo_ion_closure_from_statistics/=1\)state_power_on_off=0\.0d0",
            variables,
            re.I,
        ),
        "RF is not gated until an actual PIC ion statistic has reached Level 2",
    )
    for token in (
        "quanbo-cyl-scaled-response-bank-v2",
        "max_peak_relative_error",
        "relative_passivity_margin",
        "relative_pole_distance",
        "zero_limit_relative_error",
        "states must be in [1,128]",
    ):
        require(token in bank_fitter, f"Level-2 response-bank fitter is missing {token}")
    for token in (
        "QUANBO_ELECTRON_LANDAU_FIT_V1",
        "1 + i*nu_e/omega",
        "G(y)/d_e",
        "A_e psi_l",
        "minimum_imaginary",
    ):
        require(token in electron_fitter, f"electron response fitter is missing {token}")

    # Markov's inequality for the spectral measure of positive Kappa^2:
    # energy(lambda > kappa_max^2) / energy <= <Kappa^2>/kappa_max^2.
    kappa_rms = 0.037
    kappa_max = 0.1
    bound = min(1.0, (kappa_rms / kappa_max) ** 2)
    require(abs(bound - 0.1369) < 1.0e-15, "bad Level-2 spectral-band bound")


def main() -> int:
    check_selector_contract()
    check_jpole_pair_algebra_and_causality_gate()
    check_even_physical_branch_contract()
    check_unified_pml_continuation()
    check_level2_parallel_symbol()
    check_level2_uniform_flow_symbol()
    check_level2_runtime_contract()
    print(
        "PASS QuanBO-CYL selector compatibility, validated-level gates, "
        "Level-1/2 monolithic blocks, J=8 moments, quadratic-pair algebra, "
        "bidirectional-causality gates, unified Maxwell/auxiliary PML, "
        "checkerboard-free Level-2 symbol, "
        "uniform-flow odd-k Doppler symbol, "
        "block-GMRES, and fitted-band spectral gate"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
