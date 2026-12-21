
module productor

    use def_precision
    use system_types, only: t_particles, t_box
    use potential_LJ, only: t_lj_params, t_interaction
    use integrador_verlet, only: velocity_verlet

    implicit none
    private

    public :: produccion

contains

    subroutine produccion(particles, box, params, &
                          interaction, dt, nsteps, Ec)

        type(t_particles), intent(inout) :: particles
        type(t_box), intent(in) :: box
        type(t_lj_params), intent(in) :: params
        type(t_interaction), intent(inout) :: interaction

        real(kind=doblep), intent(in) :: dt
        integer(kind=entero), intent(in) :: nsteps
        real(kind=doblep), intent(inout) :: Ec

        integer(kind=entero) :: i, it, nreal, paso
        integer(kind=entero), parameter :: &
            unit_bin = 22, unit_medias = 24

        real(kind=doblep) :: sum_epot, sum_epot2
        real(kind=doblep) :: sum_dfiv, sum_d2fiv
        real(kind=doblep) :: sum_epotdfiv
        real(kind=doblep) :: sum_Ec, sum_Eci
        real(kind=doblep) :: sum_dfiv2, sum_dfiv2Eci
        real(kind=doblep) :: sum_dfivEci

        real(kind=doblep) :: Ecini, denominador

        !Para optimizacion solo
        integer(kind=selected_int_kind(18)) :: t_inicio, t_anterior
        integer(kind=selected_int_kind(18)) :: t_actual, frecuencia

        integer(kind=entero), parameter :: medir_cada = 10000
        integer(kind=entero), parameter :: unit_tiempos = 25

        integer(kind=entero) :: paso_anterior
        real(kind=doblep) :: segundos, rendimiento, tiempo_total


        ! ==========================================
        ! 1. APERTURA DE ARCHIVOS
        ! ==========================================

        open(unit=unit_medias, file='promedios.dat', &
             status='replace', action='write')

        write(unit_medias,'(A)') &
            '# bloque npasos <Ec> <1/Ec> <Ep> <Ep^2> ' // &
            '<dfiv> <dfiv/Ec> <Ep*dfiv> ' // &
            '<dfiv^2> <dfiv^2/Ec> <d2fiv>'

        open(unit=unit_bin, file='rv.bin', &
             status='replace', access='stream', &
             form='unformatted', action='write')

        ! Primera configuracion de produccion
        paso = 0

        write(unit_bin) paso, &
            particles%rx(:), particles%ry(:), particles%rz(:), &
            particles%vx(:), particles%vy(:), particles%vz(:)

        ! ==========================================
        ! 2. BUCLE DE BLOQUES
        ! ==========================================
        open(unit=unit_tiempos, file='rendimiento.dat', &
            status='replace', action='write')

        write(unit_tiempos,'(A)') &
            '# paso segundos_intervalo pasos_segundo tiempo_total'

        call system_clock(count=t_inicio, count_rate=frecuencia)

        t_anterior = t_inicio
        paso_anterior = 0
        do i=1,10

            ! Reiniciar acumuladores
            sum_epot = 0.d00
            sum_epot2 = 0.d00
            sum_dfiv = 0.d00
            sum_d2fiv = 0.d00
            sum_epotdfiv = 0.d00
            sum_Ec = 0.d00
            sum_Eci = 0.d00
            sum_dfiv2 = 0.d00
            sum_dfiv2Eci = 0.d00
            sum_dfivEci = 0.d00

            nreal = 0

            ! ======================================
            ! 3. EVOLUCION TEMPORAL
            ! ======================================

            do it=1,nsteps

                call velocity_verlet( &
                    particles, box, params, interaction, dt, Ec)

                paso = paso+1
                nreal = nreal+1

                ! Evitar division por cero
                if (Ec <= 0.d00) then
                    print *, 'ERROR: Ec no positiva'
                    stop
                end if

                Ecini = 1.d00/Ec

                ! ==================================
                ! 4. ACUMULACION DE OBSERVABLES
                ! ==================================

                sum_Ec = sum_Ec+Ec
                sum_Eci = sum_Eci+Ecini

                sum_epot = sum_epot+interaction%epot
                sum_epot2 = sum_epot2+interaction%epot**2

                sum_dfiv = sum_dfiv+interaction%dfiv

                sum_dfivEci = sum_dfivEci + &
                    interaction%dfiv*Ecini

                sum_epotdfiv = sum_epotdfiv + &
                    interaction%epot*interaction%dfiv

                sum_dfiv2 = sum_dfiv2 + &
                    interaction%dfiv**2

                sum_dfiv2Eci = sum_dfiv2Eci + &
                    interaction%dfiv**2*Ecini

                sum_d2fiv = sum_d2fiv+interaction%d2fiv

                ! ==================================
                ! 5. PROGRESO Y TRAYECTORIAS
                ! ==================================

                !if (mod(it,1000) == 0) then
                !    print *, 'bloque = ',i,' step = ',it
                !end if

                if (mod(it,100) == 0) then

                    write(unit_bin) paso, &
                        particles%rx(:), particles%ry(:), &
                        particles%rz(:), particles%vx(:), &
                        particles%vy(:), particles%vz(:)

                end if
                if (mod(paso,medir_cada) == 0) then

                    call system_clock(count=t_actual)

                    segundos = dble(t_actual-t_anterior)/dble(frecuencia)

                    if (segundos > 0.d00) then

                    rendimiento = dble(paso-paso_anterior)/segundos

                    tiempo_total = &
                        dble(t_actual-t_inicio)/dble(frecuencia)

                    write(unit_tiempos,'(I12,3(1X,ES20.10))') &
                    paso, segundos, rendimiento, tiempo_total

                    flush(unit_tiempos)

                    end if
                    paso_anterior = paso
                    t_anterior = t_actual

                end if
            end do

            ! ======================================
            ! 6. PROMEDIOS DEL BLOQUE
            ! ======================================

            if (nreal > 0) then

                denominador = dble(nreal)

                write(unit_medias, &
                    '(I4,1X,I12,10(1X,ES24.16E3))') &
                    i, nreal, &
                    sum_Ec/denominador, &
                    sum_Eci/denominador, &
                    sum_epot/denominador, &
                    sum_epot2/denominador, &
                    sum_dfiv/denominador, &
                    sum_dfivEci/denominador, &
                    sum_epotdfiv/denominador, &
                    sum_dfiv2/denominador, &
                    sum_dfiv2Eci/denominador, &
                    sum_d2fiv/denominador

                flush(unit_medias)
                flush(unit_bin)

            end if

        end do

        ! ==========================================
        ! 7. CIERRE
        ! ==========================================

        close(unit_medias)
        close(unit_bin)
        close(unit_tiempos)
        print *, 'PRODUCCION FINALIZADA'

    end subroutine produccion

end module productor
