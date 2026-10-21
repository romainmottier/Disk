/* Unfitted HHO for the elasto-acoustic waves on polygons */
#include "wave_application.hpp"

void run_wave_polygons(const simulation_options& geo, const uwave::wave_options& wo)
{
    run_wave_mesh<disk::generic_mesh<double, 2>>(geo, wo);
}
