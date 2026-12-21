
module system_types
    use def_precision
    implicit none
    private

    public :: t_particles, t_box

    type :: t_particles
        real(kind=doblep) :: mass = 1.0_doblep

        ! Posiciones continuas
        real(kind=doblep), allocatable :: rx(:), ry(:), rz(:)

        ! Velocidades
        real(kind=doblep), allocatable :: vx(:), vy(:), vz(:)

        ! Aceleraciones
        real(kind=doblep), allocatable :: ax(:), ay(:), az(:)       !ax(:) o mejor a(:,:) ;)
    end type t_particles

    type :: t_box
        real(kind=doblep) :: L
    end type t_box

end module system_types
!Esto recoge nuestras decisiones anteriores:
!- La masa puede ser distinta de 1, pero inicialmente es común a todas las partículas.
!- Las posiciones son continuas; no se repliegan al atravesar la caja.
!- Las aceleraciones pertenecen a t_particles.
!- La caja guarda únicamente L, que podrá variar en NPT.
!- No almacenamos N por duplicado: podemos obtenerlo con size(particles%rx).