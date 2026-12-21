module variables_comunes

      use def_precision
      implicit none

      ! ============================================================
      ! Parametros leidos desde parametros.dat
      ! ============================================================
      integer(kind=entero) :: nsteps
      integer(kind=entero) :: npmax
      real(kind=doblep) :: rho
      real(kind=doblep) :: Etot
      real(kind=doblep) :: dt
      integer(kind=entero) :: M, i0, itau
      real(kind=doblep) :: alte
      real(kind=doblep) :: nisteps
      ! ============================================================
      ! Magnitudes calculadas a partir de los parametros
      ! ============================================================
      real(kind=doblep) :: L
      real(kind=doblep) :: V
      real(kind=doblep) :: cubes
      real(kind=doblep) :: a
      real(kind=doblep) :: am
      real(kind=doblep) :: ai
      real(kind=doblep) :: Li
      real(kind=doblep) :: rc
      ! ============================================================
      ! Parametros que de momento mantenemos fijos
      ! ============================================================
      real(kind=doblep), parameter :: pi = 3.14159265359d00
      
       !no se como introducir estos parametros desde un fichero.

contains


    subroutine leer_parametros()

        character(len=20) :: nombre
        character(len=1)  :: igual
        integer(kind=entero) :: nc

        ! --------------------------------------------------------
        ! Lectura del fichero de parametros
        ! --------------------------------------------------------
        
        print *, 'PUNTO 1: Inicio del programa'
        flush(6)
        open(unit=10, file='parametros.dat', &
             status='old', action='read')
        read(10,*) nombre, igual, npmax             
        read(10,*) nombre, igual, rho       !Esto es porque en el .dat esta como "rho = 0.5"
        read(10,*) nombre, igual, Etot
        read(10,*) nombre, igual, dt
        read(10,*) nombre, igual, nsteps
        read(10,*) nombre, igual, alte
        read(10,*) nombre, igual, M         !Parametros para la equilibracion y muestreo de la relajacion. M=> Numero de medidas
        read(10,*) nombre, igual, i0        !Distancia inicial entre medidas, luego ira aumentando  
        read(10,*) nombre, igual, itau      !Numero de steps en la primera equilibracion

        close(10)
        
        print *, 'PUNTO 2: Parametros leidos'
        flush(6)
        ! --------------------------------------------------------
        ! Magnitudes derivadas
        ! --------------------------------------------------------
        nisteps = 1.d00/dble(nsteps)
        L = (dble(npmax)/rho)**(1.d00/3.d00)
        V = L*L*L
        nc = nint((dble(npmax)/4.d00)**(1.d00/3.d00))

        cubes = dble(nc)
        a  = L/cubes
        am = a/2.d00
        ai = 1/a
        Li = 1.d00/L
        rc =L/2

    end subroutine leer_parametros


end module variables_comunes