program bench_lj
    use def_precision
    use variables_comunes
    use system_types, only: t_particles, t_box
    use red_inicial, only: inicializar_FCC, inicializar_velocidades
    use potential_LJ, only: t_lj_params, t_interaction, evaluate_LJ
    use operaciones_velocidades, only: ajustar_energia_cinetica
    use integrador_verlet, only: velocity_verlet
    use omp_lib
    implicit none

    type(t_particles) :: particles
    type(t_box) :: box
    type(t_lj_params) :: lj_params
    type(t_interaction) :: interaction

    integer(kind=entero) :: idum, i, k, n_eval, n_warm, n_threads_arg
    character(len=32) :: arg1, arg2
    real(kind=doblep) :: Ec
    real(kind=doblep), allocatable :: apx_o(:), apy_o(:), apz_o(:)
    real(kind=doblep) :: epot_o, dfiv_o, d2fiv_o
    real(kind=doblep) :: max_da, d_ep, d_d1, d_d2
    integer(kind=selected_int_kind(18)) :: c0, c1, crate
    real(kind=doblep) :: t_orig, t_opt

#ifdef _WIN32
    call solicitar_alto_rendimiento()
#endif

    n_threads_arg = 6
    n_eval = 50000
    if (command_argument_count() >= 1) then
        call get_command_argument(1, arg1)
        read(arg1, *) n_threads_arg
    end if
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg2)
        read(arg2, *) n_eval
    end if

    call omp_set_dynamic(.false.)
    call omp_set_num_threads(n_threads_arg)
    call omp_set_schedule(omp_sched_dynamic, 4)

    npmax = 500
    rho = 0.5d00
    Etot = -585.d00
    dt = 0.0001d00
    nsteps = 500000
    alte = 0.2d00
    nisteps = 1.d00 / dble(nsteps)
    L = (dble(npmax)/rho)**(1.d00/3.d00)
    V = L*L*L
    cubes = 5.d00
    a = L / cubes
    am = a / 2.d00
    ai = 1.d00 / a
    Li = 1.d00 / L
    rc = L / 2.d00

    box%L = L
    lj_params%rc = rc

    allocate(particles%rx(npmax), particles%ry(npmax), particles%rz(npmax))
    allocate(particles%vx(npmax), particles%vy(npmax), particles%vz(npmax))
    allocate(particles%ax(npmax), particles%ay(npmax), particles%az(npmax))
    allocate(apx_o(npmax), apy_o(npmax), apz_o(npmax))

    particles%mass = 1.d00
    particles%ax = 0.d00; particles%ay = 0.d00; particles%az = 0.d00

    idum = -12345
    call inicializar_FCC(particles, box, alte, idum)
    call inicializar_velocidades(particles, Ec, idum)
    call evaluate_LJ(particles, box, lj_params, interaction)
    call ajustar_energia_cinetica(particles, Etot - interaction%epot, Ec)

    ! Evolucion corta para evaluar sobre una configuracion fluida realista
    n_warm = 2000
    do i = 1, n_warm
        call velocity_verlet(particles, box, lj_params, interaction, dt, Ec)
    end do

    ! Verificacion de equivalencia numerica exacta
    call potencial_LJ(particles%rx, particles%ry, particles%rz, &
                      apx_o, apy_o, apz_o, epot_o, dfiv_o, d2fiv_o)
    call evaluate_LJ(particles, box, lj_params, interaction)

    max_da = max(maxval(abs(apx_o - particles%ax)), &
                 maxval(abs(apy_o - particles%ay)), &
                 maxval(abs(apz_o - particles%az)))
    d_ep = abs(epot_o - interaction%epot)
    d_d1 = abs(dfiv_o - interaction%dfiv)
    d_d2 = abs(d2fiv_o - interaction%d2fiv)

    do k = 1, 200
        call potencial_LJ(particles%rx, particles%ry, particles%rz, &
                          apx_o, apy_o, apz_o, epot_o, dfiv_o, d2fiv_o)
        call evaluate_LJ(particles, box, lj_params, interaction)
    end do

    call system_clock(count_rate=crate)

    t_orig = -1.d00
    if (n_threads_arg == 1) then
        call system_clock(count=c0)
        do k = 1, n_eval
            call potencial_LJ(particles%rx, particles%ry, particles%rz, &
                              apx_o, apy_o, apz_o, epot_o, dfiv_o, d2fiv_o)
        end do
        call system_clock(count=c1)
        t_orig = dble(c1 - c0) / dble(crate)
    end if

    call system_clock(count=c0)
    do k = 1, n_eval
        call evaluate_LJ(particles, box, lj_params, interaction)
    end do
    call system_clock(count=c1)
    t_opt = dble(c1 - c0) / dble(crate)

    write(*, '(A,I2,A,I7,A,ES14.6,A,ES14.6,A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4)') &
        'THREADS=', n_threads_arg, ' NEVAL=', n_eval, &
        ' T_ORIG=', t_orig, ' T_OPT=', t_opt, &
        ' MAX_DA=', max_da, ' D_EP=', d_ep, ' D_D1=', d_d1, ' D_D2=', d_d2

#ifdef _WIN32
contains

    subroutine solicitar_alto_rendimiento()
        use iso_c_binding
        implicit none
        type, bind(C) :: power_throttling_state
            integer(c_int32_t) :: version
            integer(c_int32_t) :: control_mask
            integer(c_int32_t) :: state_mask
        end type
        interface
            function GetCurrentProcess() bind(C, name="GetCurrentProcess")
                import :: c_intptr_t
                integer(c_intptr_t) :: GetCurrentProcess
            end function
            function SetProcessInformation(hProcess, infoClass, info, infoSize) &
                bind(C, name="SetProcessInformation")
                import :: c_intptr_t, c_int, c_ptr, c_size_t
                integer(c_intptr_t), value :: hProcess
                integer(c_int), value :: infoClass
                type(c_ptr), value :: info
                integer(c_size_t), value :: infoSize
                integer(c_int) :: SetProcessInformation
            end function
        end interface
        type(power_throttling_state), target :: state
        integer(c_int) :: res_qos
        state%version = 1; state%control_mask = 1; state%state_mask = 0
        res_qos = SetProcessInformation(GetCurrentProcess(), 4_c_int, c_loc(state), c_sizeof(state))
    end subroutine solicitar_alto_rendimiento
#endif

end program bench_lj
