
module equilibrador

    use def_precision
    use variables_comunes, only: Etot, dt, itau, i0, M, ai, pi
    use system_types, only: t_particles, t_box
    use potential_LJ, only: t_lj_params, t_interaction
    use integrador_verlet, only: velocity_verlet
    use operaciones_velocidades, only: ajustar_energia_cinetica

    implicit none
    private

    public :: equilibracion, lambda_test

contains

    subroutine equilibracion(particles, box, params, interaction, Ec)

        type(t_particles), intent(inout) :: particles
        type(t_box), intent(in) :: box
        type(t_lj_params), intent(in) :: params
        type(t_interaction), intent(inout) :: interaction
        real(kind=doblep), intent(inout) :: Ec

        integer(kind=entero) :: it, next_m, n

        integer(kind=entero), parameter :: &
            unit_energy_local = 23, &
            unit_lambds = 33, &
            unit_rvH = 34

        real(kind=doblep) :: delta
        real(kind=doblep) :: lambdx, lambdy, lambdz, lambd

        ! =============================================
        ! 1. PREPARACION DEL MUESTREO
        ! =============================================

        if (itau <= 0 .or. i0 <= 0 .or. M <= 0) then
            print *, 'ERROR: parametros de muestreo invalidos'
            stop
        end if

        delta = log(dble(itau)/dble(i0))/dble(M)

        n = 0
        next_m = i0

        open(unit=unit_energy_local, file='energias.dat', &
             status='replace', action='write')

        open(unit=unit_lambds, file='lambdas.dat', &
             status='replace', action='write')

        open(unit=unit_rvH, file='rvH.bin', &
             status='replace', access='stream', &
             form='unformatted', action='write')

        ! =============================================
        ! 2. PRIMERA ETAPA DE EQUILIBRACION
        ! =============================================

        do it=1,itau

            call velocity_verlet( &
                particles, box, params, interaction, dt, Ec)

            ! Evolucion de las energias
            if (mod(it,5) == 0) then
                write(unit_energy_local,*) &
                    it, interaction%epot, Ec
            end if

            ! Muestreo logaritmico
            if (it == next_m) then

                call lambda_test( &
                    particles, ai, &
                    lambdx, lambdy, lambdz, lambd)

                write(unit_lambds, &
                    '(I10,4(1X,ES22.14))') &
                    it, lambdx, lambdy, lambdz, lambd

                write(unit_rvH) &
                    it, particles%vx(:), &
                        particles%vy(:), particles%vz(:)

                if (n < M) then
                    n = n+1
                    next_m = max(it+1, &
                        nint(dble(i0)*exp(dble(n)*delta)))
                else
                    next_m = huge(it)
                end if

            end if

        end do

        ! =============================================
        ! 3. REAJUSTE DE LA ENERGIA TOTAL
        ! =============================================

        print *, 'Energia antes del ajuste: ', &
            Ec + interaction%epot

        call ajustar_energia_cinetica( &
            particles, Etot-interaction%epot, Ec)

        print *, 'Energia despues del ajuste: ', &
            Ec + interaction%epot

        ! =============================================
        ! 4. SEGUNDA ETAPA DE EQUILIBRACION
        ! =============================================

        do it=1,5000

            call velocity_verlet( &
                particles, box, params, interaction, dt, Ec)

            if (mod(it,5) == 0) then
                write(unit_energy_local,*) &
                    it+itau, interaction%epot, Ec
            end if

        end do

        print *, 'EQUILIBRACION FINALIZADA'

        close(unit_rvH)
        close(unit_lambds)
        close(unit_energy_local)

    end subroutine equilibracion


    ! =============================================
    ! PARAMETRO DE ORDEN CRISTALINO
    ! =============================================

    subroutine lambda_test( &
        particles, a_inv, lambdx, lambdy, lambdz, lambd)

        type(t_particles), intent(in) :: particles
        real(kind=doblep), intent(in) :: a_inv

        real(kind=doblep), intent(out) :: &
            lambdx, lambdy, lambdz, lambd

        integer(kind=entero) :: i, n

        n = size(particles%rx)

        lambdx = 0.d00
        lambdy = 0.d00
        lambdz = 0.d00
        lambd = 0.d00

        do i=1,n

            lambdx = lambdx + &
                cos(4.d00*pi*particles%rx(i)*a_inv)

            lambdy = lambdy + &
                cos(4.d00*pi*particles%ry(i)*a_inv)

            lambdz = lambdz + &
                cos(4.d00*pi*particles%rz(i)*a_inv)

        end do

        lambd = (lambdx+lambdy+lambdz)/(3.d00*dble(n))

    end subroutine lambda_test

end module equilibrador
