
module operaciones_velocidades

    use def_precision
    use system_types, only: t_particles
    implicit none

    private
    public :: ajustar_energia_cinetica

contains

    subroutine ajustar_energia_cinetica(particles, Ec_objetivo, Ec)

        type(t_particles), intent(inout) :: particles
        real(kind=doblep), intent(in) :: Ec_objetivo
        real(kind=doblep), intent(out) :: Ec

        real(kind=doblep) :: Ec_actual, lambda

        Ec_actual = 0.5d00*particles%mass * &
            (sum(particles%vx**2) + &
             sum(particles%vy**2) + &
             sum(particles%vz**2))

        if (Ec_actual <= 0.d00) then
            print *, 'ERROR: energia cinetica inicial nula'
            pause
        end if

        if (Ec_objetivo <= 0.d00) then
            print *, 'ERROR: energia cinetica objetivo no positiva'
            pause
        end if

        lambda = sqrt(Ec_objetivo/Ec_actual)

        particles%vx(:) = lambda*particles%vx(:)
        particles%vy(:) = lambda*particles%vy(:)
        particles%vz(:) = lambda*particles%vz(:)

        Ec = Ec_objetivo

    end subroutine ajustar_energia_cinetica

end module operaciones_velocidades
