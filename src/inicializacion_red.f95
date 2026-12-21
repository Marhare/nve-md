
module red_inicial
    use def_precision
    use system_types, only: t_particles, t_box
    implicit none
    private

    public :: inicializar_FCC, inicializar_velocidades

contains

    ! ============================================
    ! 1. POSICIONES: RED FCC
    ! ============================================

    subroutine inicializar_FCC(particles, box, alte, idum)

        type(t_particles), intent(inout) :: particles
        type(t_box), intent(in) :: box
        real(kind=doblep), intent(in) :: alte
        integer(kind=entero), intent(inout) :: idum

        real(kind=doblep), external :: mi_random

        real(kind=doblep) :: b(3,4)
        real(kind=doblep) :: a, am
        real(kind=doblep) :: aleat1, aleat2, aleat3

        integer(kind=entero) :: n, nc
        integer(kind=entero) :: i, j, z, alpha, w

        n = size(particles%rx)

        ! Numero de celdas por direccion
        nc = nint((dble(n)/4.d00)**(1.d00/3.d00))

        if (4*nc**3 /= n) then
            print *, 'ERROR: N incompatible con FCC cubica'
            pause
        end if

        a = box%L/dble(nc)
        am = a/2.d00

        ! Base de la celda convencional FCC
        b(:,1) = (/0.d00,0.d00,0.d00/)
        b(:,2) = (/1.d00,1.d00,0.d00/)
        b(:,3) = (/1.d00,0.d00,1.d00/)
        b(:,4) = (/0.d00,1.d00,1.d00/)

        ! Se conserva esta primera llamada del
        ! codigo original para reproducir su
        ! secuencia de numeros aleatorios.
        aleat1 = mi_random(idum)

        w = 1

        do i=0,nc-1
            do j=0,nc-1
                do z=0,nc-1
                    do alpha=1,4

                        aleat1 = mi_random(idum)
                        aleat2 = mi_random(idum)
                        aleat3 = mi_random(idum)

                        particles%rx(w) = i*a + &
                            am*(b(1,alpha)+alte*(2*aleat1-1))

                        particles%ry(w) = j*a + &
                            am*(b(2,alpha)+alte*(2*aleat2-1))

                        particles%rz(w) = z*a + &
                            am*(b(3,alpha)+alte*(2*aleat3-1))

                        w = w+1

                    end do
                end do
            end do
        end do

    end subroutine inicializar_FCC


    ! ============================================
    ! 2. VELOCIDADES INICIALES
    ! ============================================

    subroutine inicializar_velocidades(particles, Ec, idum)

        type(t_particles), intent(inout) :: particles
        real(kind=doblep), intent(out) :: Ec
        integer(kind=entero), intent(inout) :: idum

        real(kind=doblep), external :: mi_random

        real(kind=doblep) :: aleat
        real(kind=doblep) :: px, py, pz

        integer(kind=entero) :: i, n

        n = size(particles%vx)

        px = 0.d00
        py = 0.d00
        pz = 0.d00

        ! Velocidades uniformes en [-1,1]
        do i=1,n

            aleat = mi_random(idum)
            particles%vx(i) = 2*aleat-1

            aleat = mi_random(idum)
            particles%vy(i) = 2*aleat-1

            aleat = mi_random(idum)
            particles%vz(i) = 2*aleat-1

            px = px+particles%vx(i)
            py = py+particles%vy(i)
            pz = pz+particles%vz(i)

        end do

        ! Eliminar velocidad del centro de masas
        particles%vx(:) = particles%vx(:)-px/dble(n)
        particles%vy(:) = particles%vy(:)-py/dble(n)
        particles%vz(:) = particles%vz(:)-pz/dble(n)

        ! Energia cinetica inicial
        Ec = 0.5d00*particles%mass * &
            (dot_product(particles%vx,particles%vx) + &
             dot_product(particles%vy,particles%vy) + &
             dot_product(particles%vz,particles%vz))

    end subroutine inicializar_velocidades

end module red_inicial
