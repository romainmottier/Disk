/* Unfitted HHO for the elasto-acoustic waves on polyhedra */
#include "wave_application.hpp"

void run_wave_polyhedra(const simulation_options& geo, const uwave::wave_options& wo)
{
    run_wave_mesh<disk::generic_mesh<double, 3>>(geo, wo);
}
