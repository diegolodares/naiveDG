//
// Launch include file, generated with Matlab
//   * total instantiations of read_mesh: 54
//   * system_name: { RANSSAneg }
//   * nondimensional: { true }
//   * DG_method: { standard, splitform }
//   * gradient_method: { BR1, IP, BR2 }
//   * splitform_method: { Pirozzoli, Chandrasekar }
//   * Riemann_formula: { standard_Roe, matrix_dissipation, Lax_Friedrichs }
//   * thermo_type: { ideal_gas }
//   * viscosity_law_type: { Sutherland }
//   * use_SA_IMEX_method: { false }
//   * use_p_multigrid: { false, true }
//

if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR1, splitform_method::stdDG, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR1, splitform_method::stdDG, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR1, splitform_method::stdDG, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR1, splitform_method::stdDG, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR1, splitform_method::stdDG, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR1, splitform_method::stdDG, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::IP, splitform_method::stdDG, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::IP, splitform_method::stdDG, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::IP, splitform_method::stdDG, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::IP, splitform_method::stdDG, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::IP, splitform_method::stdDG, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::IP, splitform_method::stdDG, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR2, splitform_method::stdDG, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR2, splitform_method::stdDG, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR2, splitform_method::stdDG, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR2, splitform_method::stdDG, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR2, splitform_method::stdDG, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::standard && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::standard, gradient_method::BR2, splitform_method::stdDG, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Pirozzoli, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Pirozzoli, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Pirozzoli, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Pirozzoli, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Pirozzoli, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Pirozzoli, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Chandrasekar, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Chandrasekar, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Chandrasekar, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Chandrasekar, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Chandrasekar, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR1 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR1, splitform_method::Chandrasekar, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Pirozzoli, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Pirozzoli, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Pirozzoli, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Pirozzoli, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Pirozzoli, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Pirozzoli, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Chandrasekar, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Chandrasekar, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Chandrasekar, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Chandrasekar, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Chandrasekar, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::IP && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::IP, splitform_method::Chandrasekar, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Pirozzoli, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Pirozzoli, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Pirozzoli, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Pirozzoli, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Pirozzoli, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Pirozzoli && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Pirozzoli, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Chandrasekar, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::standard_Roe && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Chandrasekar, Riemann_formula::standard_Roe, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Chandrasekar, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::matrix_dissipation && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Chandrasekar, Riemann_formula::matrix_dissipation, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == false) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Chandrasekar, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, false>(pf);
    return launch(mesh, pf);
}
if (system_name == "RANSSAneg" && nondimensional == true && chosen_DG_method == DG_method::splitform && chosen_gradient_method == gradient_method::BR2 && chosen_Riemann_formula == Riemann_formula::Lax_Friedrichs && thermo_type_name == "ideal_gas" && viscosity_law_type_name == "Sutherland" && chosen_splitform_method == splitform_method::Chandrasekar && uses_SA_IMEX_method == false && uses_p_multigrid == true) {
    auto mesh = read_mesh<compressible_RANS::SA_state, true, DG_method::splitform, gradient_method::BR2, splitform_method::Chandrasekar, Riemann_formula::Lax_Friedrichs, Ideal_gas_thermo<Sutherland_viscosity_law, true>, false, true, true>(pf);
    return launch(mesh, pf);
}

