module potential_LJ

    use def_precision
    use system_types, only: t_particles, t_box
    implicit none
    private

    public :: t_lj_params, t_interaction, evaluate_LJ

    type :: t_lj_params
        real(kind=doblep) :: rc
    end type t_lj_params

    type :: t_interaction
        real(kind=doblep) :: epot   = 0.d00
        real(kind=doblep) :: virial = 0.d00
        real(kind=doblep) :: dfiv   = 0.d00
        real(kind=doblep) :: d2fiv  = 0.d00
    end type t_interaction

    ! Copias reutilizables de las posiciones: evita reservar memoria cada paso.
    real(kind=doblep), allocatable, save :: rx_buf(:), ry_buf(:), rz_buf(:)
    integer(kind=entero), save :: buf_n = 0

contains

    subroutine evaluate_LJ(particles, box, params, interaction)
        type(t_particles), intent(inout) :: particles
        type(t_box), intent(in) :: box
        type(t_lj_params), intent(in) :: params
        type(t_interaction), intent(out) :: interaction

        integer(kind=entero) :: i, j, n, npad
        real(kind=doblep) :: L, Li, V, rc, rc2, scale_f
        real(kind=doblep) :: rxi, ryi, rzi, axi, ayi, azi
        real(kind=doblep) :: dx, dy, dz, r2, ri2, ri6, ri12, fmod
        real(kind=doblep) :: factor, inv_mass
        real(kind=doblep) :: sum_r6, sum_r12
        real(kind=doblep) :: corr_ener, corr_sum_rvp, corr_sum_r2vpp
        real(kind=doblep), parameter :: pi = 3.14159265359d00

        ! Redondeo al entero mas cercano con empates alejandose de cero.
        ! IMPORTANTE: compilar con -ffp-contract=off para impedir que FMA
        ! cambie el redondeo intermedio de dx*Li, dy*Li o dz*Li.
        ! La conversion int(...) requiere desplazamientos en el rango int32.
        real(kind=doblep), parameter :: half_ieee = nearest(0.5d00, -1.d00)

        n = size(particles%rx)
        L = box%L
        rc = params%rc

        if (L <= 0.d00 .or. rc <= 0.d00 .or. particles%mass <= 0.d00) then
            print *, 'ERROR: L, rc y masa deben ser positivos'
            stop 1
        end if

        V = L**3
        Li = 1.d00/L
        rc2 = rc*rc
        inv_mass = 1.d00/particles%mass
        scale_f = 24.d00*inv_mass

        sum_r6 = 0.d00
        sum_r12 = 0.d00

        factor = pi*dble(n)**2/(V*rc**3)
        corr_ener = 8.d00*factor*(1.d00/(3.d00*rc**6)-1.d00)/3.d00
        corr_sum_rvp = 16.d00*factor*(-2.d00/(3.d00*rc**6)+1.d00)
        corr_sum_r2vpp = 16.d00*factor*(26.d00/(3.d00*rc**6)-7.d00)

        if (buf_n /= n) then
            npad = ((n+7)/8)*8
            if (allocated(rx_buf)) deallocate(rx_buf, ry_buf, rz_buf)
            allocate(rx_buf(npad), ry_buf(npad), rz_buf(npad))
            buf_n = n
        end if

        rx_buf(1:n) = particles%rx(1:n)
        ry_buf(1:n) = particles%ry(1:n)
        rz_buf(1:n) = particles%rz(1:n)

        ! Bucle simetrico: la fuerza de cada i la calcula un solo hilo.
        ! Energia y virial: cada pareja se cuenta una vez, cuando j > i.
        !$omp parallel do default(shared) &
        !$omp& private(i,j,rxi,ryi,rzi,axi,ayi,azi,dx,dy,dz,r2,ri2,ri6,ri12,fmod) &
        !$omp& reduction(+:sum_r6,sum_r12) schedule(runtime)
        do i = 1, n
            rxi = rx_buf(i)
            ryi = ry_buf(i)
            rzi = rz_buf(i)
            axi = 0.d00
            ayi = 0.d00
            azi = 0.d00

            !$omp simd private(dx,dy,dz,r2,ri2,ri6,ri12,fmod) reduction(+:axi,ayi,azi)
            do j = 1, i-1
                dx = rxi-rx_buf(j)
                dx = dx-L*dble(int(dx*Li+sign(half_ieee,dx)))
                dy = ryi-ry_buf(j)
                dy = dy-L*dble(int(dy*Li+sign(half_ieee,dy)))
                dz = rzi-rz_buf(j)
                dz = dz-L*dble(int(dz*Li+sign(half_ieee,dz)))
                r2 = dx*dx+dy*dy+dz*dz
                ri2 = merge(1.d00,0.d00,r2<=rc2)/r2
                ri6 = ri2*ri2*ri2
                ri12 = ri6*ri6
                fmod = (2.d00*ri12-ri6)*ri2
                axi = axi+fmod*dx
                ayi = ayi+fmod*dy
                azi = azi+fmod*dz
            end do

            !$omp simd private(dx,dy,dz,r2,ri2,ri6,ri12,fmod) reduction(+:axi,ayi,azi,sum_r6,sum_r12)
            do j = i+1, n
                dx = rxi-rx_buf(j)
                dx = dx-L*dble(int(dx*Li+sign(half_ieee,dx)))
                dy = ryi-ry_buf(j)
                dy = dy-L*dble(int(dy*Li+sign(half_ieee,dy)))
                dz = rzi-rz_buf(j)
                dz = dz-L*dble(int(dz*Li+sign(half_ieee,dz)))
                r2 = dx*dx+dy*dy+dz*dz
                ri2 = merge(1.d00,0.d00,r2<=rc2)/r2
                ri6 = ri2*ri2*ri2
                ri12 = ri6*ri6
                sum_r6 = sum_r6+ri6
                sum_r12 = sum_r12+ri12
                fmod = (2.d00*ri12-ri6)*ri2
                axi = axi+fmod*dx
                ayi = ayi+fmod*dy
                azi = azi+fmod*dz
            end do

            particles%ax(i) = scale_f*axi
            particles%ay(i) = scale_f*ayi
            particles%az(i) = scale_f*azi
        end do
        !$omp end parallel do

        ! Detecta resultados no finitos; r2=0 sigue siendo un estado invalido.
        if (.not. (sum_r12>=0.d00 .and. sum_r12<=huge(1.d00))) then
            print *, 'ERROR: particulas superpuestas o resultado no finito'
            stop 1
        end if

        interaction%epot = 4.d00*(sum_r12-sum_r6)+corr_ener
        interaction%dfiv = (24.d00*(sum_r6-2.d00*sum_r12) &
                             +corr_sum_rvp)/(3.d00*V)
        interaction%d2fiv = (24.d00*(26.d00*sum_r12-7.d00*sum_r6) &
                             +corr_sum_r2vpp)/(9.d00*V*V) &
                             -2.d00*interaction%dfiv/(3.d00*V)
        interaction%virial = -3.d00*V*interaction%dfiv
    end subroutine evaluate_LJ

end module potential_LJ
