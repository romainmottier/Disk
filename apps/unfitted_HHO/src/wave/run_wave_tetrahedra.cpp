/* Unfitted HHO for the elasto-acoustic waves on tetrahedra */
#include "wave_application.hpp"

void run_wave_tetrahedra(const simulation_options& geo, const uwave::wave_options& wo)
{
    run_wave_mesh<disk::simplicial_mesh<double, 3>>(geo, wo);
}
