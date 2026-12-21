
program NVE

use def_precision
use variables_comunes
use system_types, only: t_particles, t_box
use red_inicial, only: inicializar_FCC, inicializar_velocidades
use potential_LJ, only: t_lj_params, t_interaction, evaluate_LJ
use operaciones_velocidades, only: ajustar_energia_cinetica
use integrador_verlet, only: velocity_verlet
use equilibrador, only: equilibracion
use productor, only: produccion
use omp_lib

implicit none

type(t_particles) :: particles
type(t_box) :: box

integer(kind=entero) :: idum
real(kind=doblep) :: Ec

type(t_interaction) :: interaction
type(t_lj_params)   :: lj_params

! ==========================================
! 0. Configuracion del rendimiento
! ==========================================

call omp_set_dynamic(.false.)
call omp_set_num_threads(6)
call omp_set_schedule(omp_sched_dynamic, 4)

#ifdef _WIN32
call solicitar_alto_rendimiento()
#endif

! ==========================================
! 1. Leer parametros del proyecto NVE
! ==========================================

call leer_parametros()

! ==========================================
! 2. Inicializar la caja
! ==========================================

box%L = L

! ==========================================
! 3. Reservar memoria para las particulas
! ==========================================

allocate(particles%rx(npmax), particles%ry(npmax), &
         particles%rz(npmax))

allocate(particles%vx(npmax), particles%vy(npmax), &
         particles%vz(npmax))

allocate(particles%ax(npmax), particles%ay(npmax), &
         particles%az(npmax))

particles%mass = 1.d00

particles%ax(:) = 0.d00
particles%ay(:) = 0.d00
particles%az(:) = 0.d00

! ==========================================
! 4. Inicializar posiciones FCC
! ==========================================

idum = -12345

call inicializar_FCC(particles, box, alte, idum)

! ==========================================
! 5. Inicializar velocidades
! ==========================================

call inicializar_velocidades(particles, Ec, idum)

! Configurar el radio de corte
lj_params%rc = box%L/2.d00

! Calcular energia potencial y aceleraciones
call evaluate_LJ(particles, box, lj_params, interaction)

print *, "Energia potencial", interaction%epot

call ajustar_energia_cinetica( &
    particles, Etot-interaction%epot, Ec)

! ==========================================
! 6. Comprobar la inicializacion
! ==========================================

print *, 'Numero de particulas: ', size(particles%rx)
print *, 'Lado de la caja: ', box%L
print *, 'Densidad: ', dble(npmax)/box%L**3
print *, 'Energia cinetica inicial: ', Ec

! ==========================================
! 7. Etapa de equilibracion
! ==========================================

call equilibracion(particles, box, lj_params, interaction, Ec)

! ==========================================
! 8. Etapa de produccion
! ==========================================

call produccion( &
    particles, box, lj_params, interaction, dt, nsteps, Ec)

#ifdef _WIN32
contains

    ! Solicita a Windows que no limite la velocidad de
    ! ejecucion del proceso mediante EcoQoS.

    subroutine solicitar_alto_rendimiento()

        use iso_c_binding
        implicit none

        type, bind(C) :: power_throttling_state
            integer(c_int32_t) :: version
            integer(c_int32_t) :: control_mask
            integer(c_int32_t) :: state_mask
        end type

        interface
            function GetCurrentProcess() &
                bind(C, name="GetCurrentProcess")
                import :: c_intptr_t
                integer(c_intptr_t) :: GetCurrentProcess
            end function

            function SetProcessInformation(hProcess, infoClass, &
                info, infoSize) bind(C, name="SetProcessInformation")
                import :: c_intptr_t, c_int, c_ptr, c_size_t
                integer(c_intptr_t), value :: hProcess
                integer(c_int), value :: infoClass
                type(c_ptr), value :: info
                integer(c_size_t), value :: infoSize
                integer(c_int) :: SetProcessInformation
            end function

            function GetLastError() bind(C, name="GetLastError")
                import :: c_int32_t
                integer(c_int32_t) :: GetLastError
            end function
        end interface

        type(power_throttling_state), target :: state
        integer(c_int) :: resultado

        state%version = 1
        state%control_mask = 1
        state%state_mask = 0

        resultado = SetProcessInformation( &
            GetCurrentProcess(), 4_c_int, &
            c_loc(state), c_sizeof(state))

        if (resultado == 0) then
            print *, 'ADVERTENCIA: HighQoS no activado.'
            print *, 'Error Windows: ', GetLastError()
        end if

    end subroutine solicitar_alto_rendimiento
#endif

end program NVE
