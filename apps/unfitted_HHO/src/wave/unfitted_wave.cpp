/*
 * Unfitted HHO methods for the elasto-acoustic wave equations, in their
 * first-order (velocity-stress / velocity-pressure) and second-order
 * (displacement / potential) formulations, with explicit time schemes.
 *
 * Geometry options (as unfitted_HHO): -M mesh (0 quadrangles, 1 triangles,
 * 2 polygons, 3 hexahedra, 4 tetrahedra, 5 polyhedra), -k/-K degrees,
 * -l/-L levels, -N cells per direction of the level 0, -i interface, -R
 * radius, -a threshold of the ill-cut cells, -P pairing, -g interface
 * representation, -x local refinement.
 * Wave options: --formulation 1|2, --method agglo|ext|none, --solid neg|pos,
 * --tf, --cfl, --steps, --scheme erk1..erk4|leapfrog, --faces direct|splitting,
 * --eta-f, --eta-s, --stab-h, --gamma, --gamma-factor, --gamma-local,
 * --eta-N, --eta-M (polynomial extension: weights of s^N and of the mass
 * stabilization), --ext-mass cluster|own (L2 products of the reconstruction of
 * the extension), --theta-mass, --eta-M-thin, --thin-cluster (mass
 * stabilization of the thin subcells, the clusters of the extension measured
 * as a whole), --gamma-cut (cap of the weights of the cut subcells, second
 * order), --coupling upwind|central (first order), --rho-f, --c-f, --rho-s,
 * --cp, --cs, --problem coupled|free|solid2 (fluid-solid, free surface of
 * the solid, two solids), --rho-s2, --cp2, --cs2 (second solid), --interface
 * pseudo|upwind, --pf-weights bem|mu (free and solid2), --energy,
 * --time poly|zero|sin (time
 * dependence of the manufactured solution), --cfl-study 1, --cfl-cert 1
 * (second order: certified bound of the stable time step by groups, assembled
 * matrices; with --cfl-study 2, the certificate only), --cfl-adapt 1 (second
 * order: weights of the mass stabilizations and of the stabilization of the
 * cut elements adapted group by group so that the time step is that of the
 * uncut cells),
 * --test 1 (application: Ricker source in the fluid, --src x,y[,z], --f0,
 * --t0, --src-width, --snapshots t1,t2,..., --grid n, --energy-every n,
 * --init-gauss 1 (initial Gaussian pressure instead of the source),
 * --sensors x,y;x,y;... (time series of the primal fields)).
 * Interface -i 9: line through (0.5, 0.48) at the angle -R (degrees,
 * default 20) with the x axis (fluid above).
 * Example (first order, circle, k = 0..3, levels 0..4):
 *   ./unfitted_wave -k 3 -l 4 --formulation 1
 */

#include <getopt.h>
#include <iostream>
#include <sstream>
#include <string>

#include "unfitted_wave_run.hpp"

int main(int argc, char** argv)
{
    simulation_options geo;
    geo.refinement = 3;
    uwave::wave_options wo;

    static struct option longopts[] = {
        {"formulation", required_argument, nullptr, 1000},
        {"method",      required_argument, nullptr, 1001},
        {"solid",       required_argument, nullptr, 1002},
        {"tf",          required_argument, nullptr, 1003},
        {"cfl",         required_argument, nullptr, 1004},
        {"steps",       required_argument, nullptr, 1005},
        {"scheme",      required_argument, nullptr, 1006},
        {"faces",       required_argument, nullptr, 1007},
        {"eta-f",       required_argument, nullptr, 1008},
        {"eta-s",       required_argument, nullptr, 1009},
        {"stab-h",      required_argument, nullptr, 1010},
        {"gamma",       required_argument, nullptr, 1011},
        {"gamma-factor",required_argument, nullptr, 1012},
        {"gamma-local", required_argument, nullptr, 1013},
        {"rho-f",       required_argument, nullptr, 1014},
        {"c-f",         required_argument, nullptr, 1015},
        {"rho-s",       required_argument, nullptr, 1016},
        {"cp",          required_argument, nullptr, 1017},
        {"cs",          required_argument, nullptr, 1018},
        {"energy",      required_argument, nullptr, 1019},
        {"fp-tol",      required_argument, nullptr, 1020},
        {"fp-max",      required_argument, nullptr, 1021},
        {"cfl-study",   required_argument, nullptr, 1022},
        {"time",        required_argument, nullptr, 1023},
        {"eta-N",       required_argument, nullptr, 1024},
        {"eta-M",       required_argument, nullptr, 1025},
        {"test",        required_argument, nullptr, 1026},
        {"src",         required_argument, nullptr, 1027},
        {"f0",          required_argument, nullptr, 1028},
        {"t0",          required_argument, nullptr, 1029},
        {"src-width",   required_argument, nullptr, 1030},
        {"snapshots",   required_argument, nullptr, 1031},
        {"grid",        required_argument, nullptr, 1032},
        {"energy-every",required_argument, nullptr, 1033},
        {"split-dep",   required_argument, nullptr, 1034},
        {"dump",        required_argument, nullptr, 1035},
        {"matrix-free", required_argument, nullptr, 1036},
        {"init",        required_argument, nullptr, 1037},
        {"init-gauss",  required_argument, nullptr, 1038},
        {"sensors",     required_argument, nullptr, 1039},
        {"coupling",    required_argument, nullptr, 1040},
        {"eta-M-thin",  required_argument, nullptr, 1042},
        {"theta-mass",  required_argument, nullptr, 1043},
        {"gamma-cut",   required_argument, nullptr, 1044},
        {"ext-mass",    required_argument, nullptr, 1045},
        {"fp-test",     required_argument, nullptr, 1046},
        {"cluster-h",   required_argument, nullptr, 1047},
        {"thin-cluster", required_argument, nullptr, 1048},
        {"fat-own",     required_argument, nullptr, 1056},
        {"cfl-cert",    required_argument, nullptr, 1057},
        {"pair-ring",   required_argument, nullptr, 1058},
        {"dep-h-own",   required_argument, nullptr, 1059},
        {"cfl-adapt",   required_argument, nullptr, 1060},
        {"line-y",      required_argument, nullptr, 1061},
        {"problem",     required_argument, nullptr, 1050},
        {"rho-s2",      required_argument, nullptr, 1051},
        {"cp2",         required_argument, nullptr, 1052},
        {"cs2",         required_argument, nullptr, 1053},
        {"interface",   required_argument, nullptr, 1054},
        {"pf-weights",  required_argument, nullptr, 1055},
        {nullptr, 0, nullptr, 0}
    };

    int ch;
    while ((ch = getopt_long(argc, argv, "M:l:L:k:K:i:R:N:x:a:P:g:r:b:", longopts, nullptr)) != -1) {
        switch (ch) {
            case 'M': geo.mesh = std::atoi(optarg); break;
            case 'l': geo.l_divs = std::atoi(optarg); break;
            case 'L': geo.l_min = std::atoi(optarg); break;
            case 'k': geo.degree = std::atoi(optarg); break;
            case 'K': geo.k_min = std::atoi(optarg); break;
            case 'i': geo.lv_set = std::atoi(optarg); break;
            case 'R': geo.radius = std::atof(optarg); break;
            case 'N': geo.base_cells = std::atoi(optarg); break;
            case 'x': geo.refinement = std::atoi(optarg); break;
            case 'a': geo.threshold = std::atof(optarg); break;
            case 'P': geo.pairing = std::atoi(optarg); break;
            case 'g': geo.curve = std::atoi(optarg); break;
            case 'r': geo.int_refsteps = std::atoi(optarg); break;
            case 'b': geo.basis = std::atoi(optarg); break;
            case 1000: wo.formulation = std::atoi(optarg); break;
            case 1001: {
                std::string m = optarg;
                wo.method = (m == "agglo") ? 0 : (m == "ext") ? 1 : (m == "none") ? 2 : 99;
                break;
            }
            case 1002: wo.solid_negative = (std::string(optarg) != "pos"); break;
            case 1003: wo.tf = std::atof(optarg); break;
            case 1004: wo.cfl = std::atof(optarg); break;
            case 1005: wo.steps = std::atoi(optarg); break;
            case 1006: wo.scheme = optarg; break;
            case 1007: wo.faces = optarg; break;
            case 1008: wo.eta_f = std::atof(optarg); break;
            case 1009: wo.eta_s = std::atof(optarg); break;
            case 1010: wo.stab_h = std::atoi(optarg) != 0; break;
            case 1011: wo.gamma = std::atof(optarg); break;
            case 1012: wo.gamma_factor = std::atof(optarg); break;
            case 1013: wo.gamma_local = std::atoi(optarg) != 0; break;
            case 1014: wo.mat.rho_f = std::atof(optarg); break;
            case 1015: wo.mat.c_f = std::atof(optarg); break;
            case 1016: wo.mat.rho_s = std::atof(optarg); break;
            case 1017: wo.mat.cp = std::atof(optarg); break;
            case 1018: wo.mat.cs = std::atof(optarg); break;
            case 1019: wo.energy = std::atoi(optarg) != 0; break;
            case 1020: wo.fp_tol = std::atof(optarg); break;
            case 1021: wo.fp_max = std::atoi(optarg); break;
            case 1022: wo.cfl_study = std::atoi(optarg); break;
            case 1023:   // zero (default), poly, sin, sin0 (sinusoidal, fields vanishing at t = 0), cos0 (1 - cos,
                         // fields and time derivatives vanishing at t = 0)
                wo.time_poly = (std::string(optarg) != "sin" && std::string(optarg) != "sin0"
                                && std::string(optarg) != "cos0");
                wo.time_zero = (std::string(optarg) == "zero");
                wo.sin_zero = (std::string(optarg) == "sin0");
                wo.cos_zero = (std::string(optarg) == "cos0");
                break;
            case 1024: wo.eta_N = std::atof(optarg); wo.eta_N_set = true; break;
            case 1025: wo.eta_M = std::atof(optarg); break;
            case 1026: wo.test = std::atoi(optarg); break;
            case 1027: {
                std::stringstream ss(optarg);
                std::string tok;
                for (size_t d = 0; d < 3 && std::getline(ss, tok, ','); d++)
                    wo.src[d] = std::stod(tok);
                break;
            }
            case 1028: wo.f0 = std::atof(optarg); break;
            case 1029: wo.t0 = std::atof(optarg); break;
            case 1030: wo.src_width = std::atof(optarg); break;
            case 1031: wo.snapshots = optarg; break;
            case 1032: wo.grid = std::atoi(optarg); break;
            case 1033: wo.energy_every = std::max(1, std::atoi(optarg)); break;
            case 1034: wo.split_dep = std::atof(optarg); break;
            case 1035: wo.dump = std::atoi(optarg) != 0; break;
            case 1036: wo.matrix_free = std::atoi(optarg) != 0; break;
            case 1037: wo.init = optarg; break;
            case 1038: wo.init_gauss = std::atoi(optarg) != 0; break;
            case 1039: wo.sensors = optarg; break;
            case 1040: wo.coupling = optarg; break;
            case 1042: wo.eta_M_thin = std::atof(optarg); break;
            case 1043: wo.theta_mass = std::atof(optarg); break;
            case 1044: wo.gamma_cut = optarg; break;
            case 1045: wo.ext_mass = optarg; break;
            case 1046: wo.fp_test = optarg; break;
            case 1047: wo.cluster_h = std::atoi(optarg) != 0; break;
            case 1048: wo.thin_cluster = std::atoi(optarg) != 0; break;
            case 1056: wo.fat_own = std::atoi(optarg) != 0; break;
            case 1058: wo.pair_ring = std::atoi(optarg); break;
            case 1059: wo.dep_h_own = std::atoi(optarg) != 0; break;
            case 1060: wo.cfl_adapt = std::atoi(optarg) != 0; break;
            case 1061: geo.line_y = std::atof(optarg); break;
            case 1057: wo.cfl_cert = std::atoi(optarg) != 0; if (wo.cfl_cert) wo.matrix_free = false; break;
            case 1050: wo.problem = optarg; break;
            case 1051: wo.mat.rho_s2 = std::atof(optarg); break;
            case 1052: wo.mat.cp2 = std::atof(optarg); break;
            case 1053: wo.mat.cs2 = std::atof(optarg); break;
            case 1054: wo.interface = optarg; break;
            case 1055: wo.pf_weights = optarg; break;
            default:
                std::cout << "wrong arguments" << std::endl;
                return 1;
        }
    }
    if (wo.method > 2) {
        std::cout << "--method agglo|ext|none" << std::endl;
        return 1;
    }
    if (wo.problem != "coupled" && wo.problem != "free" && wo.problem != "solid2") {
        std::cout << "--problem coupled|free|solid2" << std::endl;
        return 1;
    }
    wo.mat.fluid  = (wo.problem == "coupled");
    wo.mat.solid2 = (wo.problem == "solid2");

    std::cout << "    Mesh -M " << geo.mesh << " (" << mesh_kind_name(geo.mesh) << "), interface -i " << geo.lv_set
              << ", degrees " << geo.k_min << ".." << geo.degree << ", levels " << geo.l_min << ".." << geo.l_divs
              << ", threshold " << geo.threshold << std::endl;

    switch (mesh_kind(geo.mesh)) {
        case mesh_kind::quadrangles: run_wave_quadrangles(geo, wo); break;
        case mesh_kind::triangles:   run_wave_triangles(geo, wo); break;
        case mesh_kind::polygons:    run_wave_polygons(geo, wo); break;
        case mesh_kind::hexahedra:   run_wave_hexahedra(geo, wo); break;
        case mesh_kind::tetrahedra:  run_wave_tetrahedra(geo, wo); break;
        case mesh_kind::polyhedra:   run_wave_polyhedra(geo, wo); break;
        default:
            std::cout << "Unknown mesh " << geo.mesh << std::endl;
            return 1;
    }
    return 0;
}
