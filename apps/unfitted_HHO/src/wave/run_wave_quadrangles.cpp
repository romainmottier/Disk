/* Unfitted HHO for the elasto-acoustic waves on quadrangles */
#include "unfitted_wave_run.hpp"

void run_wave_quadrangles(const simulation_options& geo, const uwave::wave_options& wo)
{
    run_wave_mesh<disk::cartesian_mesh<double, 2>>(geo, wo);
}
