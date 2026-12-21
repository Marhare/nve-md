
module integrador_verlet

    use def_precision
    use system_types, only: t_particles, t_box
    use potential_LJ, only: t_lj_params, t_interaction, evaluate_LJ

    implicit none
    private

    public :: velocity_verlet

contains

    subroutine velocity_verlet(particles, box, params, interaction, dt, Ec)

        type(t_particles), intent(inout) :: particles
        type(t_box), intent(in) :: box
        type(t_lj_params), intent(in) :: params
        type(t_interaction), intent(out) :: interaction

        real(kind=doblep), intent(in) :: dt
        real(kind=doblep), intent(out) :: Ec

        real(kind=doblep) :: dt2

        dt2 = dt/2.d00

        ! =====================================
        ! 1. Primer medio paso de velocidades
        ! =====================================

        particles%vx(:) = particles%vx(:) + dt2*particles%ax(:)
        particles%vy(:) = particles%vy(:) + dt2*particles%ay(:)
        particles%vz(:) = particles%vz(:) + dt2*particles%az(:)

        ! =====================================
        ! 2. Actualizacion de posiciones
        ! =====================================

        particles%rx(:) = particles%rx(:) + dt*particles%vx(:)
        particles%ry(:) = particles%ry(:) + dt*particles%vy(:)
        particles%rz(:) = particles%rz(:) + dt*particles%vz(:)

        ! =====================================
        ! 3. Calcular nuevas aceleraciones
        ! =====================================

        call evaluate_LJ(particles, box, params, interaction)

        ! =====================================
        ! 4. Segundo medio paso de velocidades
        ! =====================================

        particles%vx(:) = particles%vx(:) + dt2*particles%ax(:)
        particles%vy(:) = particles%vy(:) + dt2*particles%ay(:)
        particles%vz(:) = particles%vz(:) + dt2*particles%az(:)

        ! =====================================
        ! 5. Energia cinetica
        ! =====================================

        Ec = 0.5d00*particles%mass * &
            (sum(particles%vx(:)**2) + &
             sum(particles%vy(:)**2) + &
             sum(particles%vz(:)**2))

    end subroutine velocity_verlet

end module integrador_verlet
