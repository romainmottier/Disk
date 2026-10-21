/* Unfitted HHO for the elasto-acoustic waves on triangles */
#include "unfitted_wave_run.hpp"

void run_wave_triangles(const simulation_options& geo, const uwave::wave_options& wo)
{
    run_wave_mesh<disk::simplicial_mesh<double, 2>>(geo, wo);
}
