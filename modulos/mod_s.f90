module mod_sencillo_fis
    implicit none
    integer, parameter :: dp = kind(0.0d0)
    real(dp), allocatable :: val_sim1(:,:), val_sim2(:,:)! Datos experimentales cargados en memoria

    type :: url_rutas
        character(len=150) :: carp_plant, carpeta, nombre_imagen
        character(len=250) :: rutaruta
    end type url_rutas

    type(url_rutas) :: ruta
    
    ! Estructura para guardar la configuración óptica (evita variables globales)
    type :: parametros_arreglo
        real(dp) :: di, nlp, z0, alfa, beta, gamma, phi, delta
        integer :: np
    end type parametros_arreglo

    type(parametros_arreglo) :: setup_global

contains

    !Inicialización

    subroutine rutas_carpetas()
        implicit none
        open(30,file='urlcarpetas.txt',status='old',action='read')
            read(30,'(A)') ruta%carp_plant
        close(30)

        open(30,file=trim(ruta%carp_plant)//'/#espejo_a_simular.txt',status='old',action='read')
            read(30,'(A)') ruta%carpeta
        close(30)

        ruta%rutaruta=trim(ruta%carp_plant)//'/'//trim(ruta%carpeta)

        open(30,file=trim(ruta%rutaruta)//'/ruta.txt',status='old',action='read')
            read(30,'(A)') ruta%nombre_imagen
        close(30)
    endsubroutine

    subroutine leer_parametros_simulacion()
        implicit none
        ! setup_global%di = 14.0_dp; setup_global%nlp = 50.0_dp; setup_global%z0= 99.5_dp
        ! setup_global%alfa = 0.0_dp; setup_global%beta = 0.0_dp; setup_global%gamma= 99.5_dp
        ! setup_global%np=50; setup_global%phi=0.0_dp
        open(30,file= trim(ruta%rutaruta) // '/datos_' // trim(ruta%nombre_imagen) // '.txt',status='old',action='read') !trim(rutas%ruta_datos)
        read(30,*)
        read(30,*) setup_global%di,setup_global%nlp,setup_global%z0,setup_global%alfa,setup_global%beta,setup_global%gamma,&
        &setup_global%np,setup_global%phi
        close(30)
    end subroutine leer_parametros_simulacion

    ! subroutine numero_azar(v1,v2)
    !     !Ver si es mejor subrutina o una función, para dar rango y paso. 
    !     implicit none
    !     real(dp), intent(in):: val_in,num_decim,rango
    !     real(dp), intent(out):: v1,v2
    !     real(dp) :: a,b

    !     call random_number(a); call random_number(b); 
    !     write(*,'(A,F20.16)') 'Sin redondear Valor de a =', a
    !     write(*,'(A,F20.17)') 'Sin redondear Valor de b =', b
    !     ! Redondea a 4 decimales
    !     a = anint(a * 10.0_dp) / 10.0_dp
    !     b = anint(b * 10.0_dp) / 10.0_dp
    !     write(*,'(A,F20.16)') 'Redondeado Valor de a =', a
    !     write(*,'(A,F20.17)') 'Redondeado Valor de b =', b

    !     v1 = 100.0_dp + a
    !     v2 = 0.0_dp + b
    ! endsubroutine numero_azar

    subroutine decimal_azar(num_decim,d1,d2)
        !Ver si es mejor subrutina o una función, para dar rango y paso. 
        implicit none
        real(dp), intent(in):: num_decim
        real(dp), intent(out):: d1,d2

        call random_number(d1); call random_number(d2); 
        write(*,'(A,F20.16)') 'Sin redondear Valor de a =', d1
        write(*,'(A,F20.17)') 'Sin redondear Valor de b =', d2
        ! Redondea a 4 decimales
        d1 = anint(d1 * num_decim) / num_decim
        d2 = anint(d2 * num_decim) / num_decim
    endsubroutine decimal_azar

    subroutine parameter_azar(num_decim,min_val,max_val,paramet)
        !Ver si es mejor subrutina o una función, para dar rango y paso. 
        implicit none
        real(dp), intent(in):: num_decim,min_val,max_val
        real(dp), intent(out):: paramet


        call random_number(paramet);

        paramet=min_val + paramet * (max_val - min_val)
        write(*,'(A,F20.16)') 'Sin redondear Valor de a =', paramet

        paramet=anint(paramet*num_decim)/num_decim
    endsubroutine parameter_azar

    function func_param_azar(cantidad_decim, min_val, max_val) result(paramet)
        implicit none
        ! Recibe el factor (10.0, 100.0, etc.), el mínimo y el máximo
        integer, intent(in) :: cantidad_decim
        real(dp), intent(in) :: min_val, max_val
        real(dp) :: factor_decim
        real(dp)             :: paramet
        integer :: i
        
        ! 1. Genera el número aleatorio base en [0.0, 1.0)
        call random_number(paramet)
        
        ! 2. Escala al rango físico real
        paramet = min_val + paramet * (max_val - min_val)
        
        ! 3. Redondea usando tu factor basado en potencias de 10
        factor_decim=1.0_dp
        do i = 1, cantidad_decim
            factor_decim=factor_decim*10 
        end do
        paramet = anint(paramet * factor_decim) / factor_decim
    end function func_param_azar

    !Simulaciones

    subroutine ronchigrama_simulado_cos(rc, k)
        real(dp), intent(in) :: rc, k
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file="salida/ronchigrama_comp.txt",status='replace')
        do i=-setup_global%np,setup_global%np 
        do j=-setup_global%np,setup_global%np 
            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            write(40,*) txron,tyron,(dcos(argx)+1)/2
        enddo   
        enddo
        close(40)
    end subroutine ronchigrama_simulado_cos

    subroutine ronchigrama_simulado_bin(rc, k)
        real(dp), intent(in) :: rc, k
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file="salida/ronchigrama_comp.txt",status='replace')
        do i=-setup_global%np,setup_global%np 
        do j=-setup_global%np,setup_global%np 
            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            if(dcos(argx)>0.0_dp) then
                write(40,*) txron,tyron
            endif
        enddo   
        enddo
        close(40)
    end subroutine ronchigrama_simulado_bin

    subroutine franja_ronchigrama_simulado_cos(rc,k,valor_y1,valor_y2,NomArc)
        real(dp), intent(in) :: rc, k
        integer, intent(in) :: valor_y1,valor_y2
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file=trim(NomArc),status='replace')
        do i=-setup_global%np,setup_global%np 
        do j=valor_y1,valor_y2
            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            write(40,*) txron,(dcos(argx)+1)/2
        enddo   
        enddo
        close(40)
    end subroutine franja_ronchigrama_simulado_cos

    subroutine franja_ronchigrama_simulado_bin(rc,k,valor_y1,valor_y2,NomArc)
        real(dp), intent(in) :: rc, k
        integer, intent(in) :: valor_y1,valor_y2
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file=trim(NomArc),status='replace')
        do i=-setup_global%np,setup_global%np 
        do j=valor_y1,valor_y2
            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            if(dcos(argx)>0.0_dp) then
                write(40,*) txron,tyron
            endif
        enddo   
        enddo
        close(40)
    end subroutine franja_ronchigrama_simulado_bin

    subroutine franja_simetrico_ronchigrama_simulado_cos(rc,k,valor_y,NomArc)
        real(dp), intent(in) :: rc, k
        integer, intent(in) :: valor_y
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file=trim(NomArc),status='replace')
        do i=-setup_global%np,setup_global%np 
        do j=-valor_y,valor_y
            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            write(40,*) txron,(dcos(argx)+1)/2
        enddo   
        enddo
        close(40)
    end subroutine franja_simetrico_ronchigrama_simulado_cos

    subroutine franja_simetrico_ronchigrama_simulado_bin(rc,k,valor_y,NomArc)
        real(dp), intent(in) :: rc, k
        integer, intent(in) :: valor_y
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file=trim(NomArc),status='replace')
        do i=-setup_global%np,setup_global%np 
        do j=-valor_y,valor_y
            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            if(dcos(argx)>0.0_dp) then
                write(40,*) txron,tyron
            endif
        enddo   
        enddo
        close(40)
    end subroutine franja_simetrico_ronchigrama_simulado_bin

    subroutine fila_ronchigrama_simulado_cos(rc,k,valor_y,NomArc)
        real(dp), intent(in) :: rc, k
        integer, intent(in) :: valor_y
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file=trim(NomArc),status='replace')
        do i=-setup_global%np,setup_global%np 
           j=valor_y
            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            write(40,*) txron,(dcos(argx)+1)/2   
        enddo
        close(40)
    end subroutine fila_ronchigrama_simulado_cos

    subroutine fila_ronchigrama_simulado_bin(rc,k,valor_y,NomArc)
        real(dp), intent(in) :: rc, k
        integer, intent(in) :: valor_y
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file=trim(NomArc),status='replace')
        do i=-setup_global%np,setup_global%np 
           j=valor_y

            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            write(40,*) txron,(dcos(argx)+1)/2   
        enddo
        close(40)
    end subroutine fila_ronchigrama_simulado_bin

    subroutine fila_diam_ronchigrama_simulado_cos_array(rc,k,val_sim)
        real(dp), intent(in) :: rc, k
        real(dp), intent(inout) :: val_sim(:,:)
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j,cont
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc
        cont=0

        !open(40,file=trim(NomArc),status='replace')
           j=0; cont=0
        do i=-setup_global%np,setup_global%np 
            cont=cont+1

            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            !write(40,*) txron,(dcos(argx)+1)/2  
            val_sim(cont,1)= txron; val_sim(cont,2)= (dcos(argx)+1)/2  
        enddo
        !close(40)
    end subroutine fila_diam_ronchigrama_simulado_cos_array

    subroutine fila_diam_ronchigrama_simulado_cos(rc,k,NomArc)
        real(dp), intent(in) :: rc, k
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j,cont
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc
        cont=0

        open(40,file=trim(NomArc),status='replace')
           j=0; cont=0
        do i=-setup_global%np,setup_global%np 
            cont=cont+1

            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            write(40,*) txron,(dcos(argx)+1)/2  
        enddo
        close(40)
    end subroutine fila_diam_ronchigrama_simulado_cos

    subroutine fila_diam_ronchigrama_simulado_bin(rc,k,NomArc)
        real(dp), intent(in) :: rc, k
        character(len=20), intent(in) :: NomArc
        real(dp) :: delta,sdi,c,x,y,ra,raiz,z,zx,zy,raiz_max,z_max
        real(dp) :: deno,numx0,numy0,tx,ty,txron,tyron,argx,argy
        real(dp), parameter :: pi=3.1415926535_dp !Buscar si estoy siendo redundante
        integer :: i,j
    
        delta=2.54_dp/setup_global%nlp; sdi=setup_global%di/2.0_dp; c=1.0_dp/rc

        open(40,file=trim(NomArc),status='replace')
        do i=-setup_global%np,setup_global%np 
           j=0

            x=dfloat(i)*sdi/dfloat(setup_global%np)
            y=dfloat(j)*sdi/dfloat(setup_global%np)

            ra=dsqrt(x**2+y**2)

            if (ra > sdi) cycle

            raiz=sqrt(1.0_dp-(k+1.0_dp)*c*c*ra*ra)
            z=(c*ra*ra/(1.0_dp+raiz)); zx=c*x/raiz; zy=c*y/raiz

            raiz_max = sqrt(1.0_dp-(k+1.0_dp)*c*c*sdi*sdi)
            z_max = (c*sdi*sdi)/(1.0_dp+raiz_max)

            deno=(setup_global%gamma-z)*(1.0_dp-zx*zx-zy*zy)+2.0_dp*(zx*(x-setup_global%alfa)+zy*(y-setup_global%beta))
            numx0=(x-setup_global%alfa)*(1.0_dp-zx*zx+zy*zy)-2.0_dp*zx*(zy*(y-setup_global%beta)+(setup_global%gamma-z))
            numy0=(y-setup_global%beta)*(1.0_dp+zx*zx-zy*zy)-2.0_dp*zy*(zx*(x-setup_global%alfa)+(setup_global%gamma-z))

            tx=x+(setup_global%z0-z)*numx0/deno; ty=y+(setup_global%z0-z)*numy0/deno
            txron=x+(z_max-z)*numx0/deno; tyron=y+(z_max-z)*numy0/deno
            argx=(2.0_dp*pi*tx/delta); argy=(2.0_dp*pi*tx/delta)

            write(40,*) txron,(dcos(argx)+1)/2   
        enddo
        close(40)
    end subroutine fila_diam_ronchigrama_simulado_bin

    !Graficadores

    subroutine grafica_compar(rc,k)
        implicit none
        real(dp), intent(in) :: rc, k
        character(len=72) :: Valor_rc_str, Valor_k_str, Valor_z_str

        write(Valor_rc_str, '(F14.8)') rc; write(Valor_k_str, '(F12.8)') k    
        write(Valor_z_str, '(F12.8)') setup_global%z0

        open(unit=30, file='salida/grafica_comp.txt', status='replace')
         write(30,*) 'set xlabel "eje pixeles (cm)"'
         write(30,*) 'set ylabel "eje irradiancia (escala de grises)"'
         write(30,*) 'set size ratio 1'
         write(30,*) 'set title "Comparación z_0='//trim(Valor_z_str)//': sim1 desc, sim2 k='//trim(Valor_k_str)//' y rc='//trim(Valor_rc_str)//'"'
         write(30,*) 'set grid'
         write(30,*) 'set grid'
         write(30,*) 'plot "salida/sim1.txt" using 1:2 with lines title "sim1","salida/sim2.txt" using 1:2 with lines'
        close(30)
      call system('gnuplot -p salida/grafica_comp.txt')
    endsubroutine grafica_compar

    subroutine grafica_fila(rc,k)
        implicit none
        real(dp), intent(in) :: rc, k
        character(len=72) :: Valor_rc_str, Valor_k_str, Valor_z_str

        write(Valor_rc_str, '(F14.8)') rc; write(Valor_k_str, '(F12.8)') k    
        write(Valor_z_str, '(F12.8)') setup_global%z0

        open(unit=30, file='Datos_Grafica_Ronchi_Fila.txt', status='replace')
         write(30,*) 'set xlabel "eje pixeles (cm)"'
         write(30,*) 'set ylabel "eje irradiancia (escala de grises)"'
         write(30,*) 'set title "z_0='//trim(Valor_z_str)//', k='//trim(Valor_k_str)//' y rc='//trim(Valor_rc_str)//'"'
         write(30,*) 'set grid'
         write(30,*) 'plot "ronchigrama_fila.txt"'
        close(30)
        call system('gnuplot -p Datos_Grafica_Ronchi_Fila.txt')
    endsubroutine grafica_fila

    subroutine grafica_completo_bin(Valor_rc_str,Valor_k_str)
        implicit none
        character(len=72), intent(in) :: Valor_rc_str, Valor_k_str
        character(len=72) :: Valor_z_str
        character(len=200) :: texto_titulo
        
        write(Valor_z_str, '(F12.8)') setup_global%z0  
        
        texto_titulo = 'set title "z_0=' // trim(adjustl(Valor_z_str)) //', k=' // trim(adjustl(Valor_k_str)) // &
        ' y rc=' // trim(adjustl(Valor_rc_str)) // '"'

        open(unit=30, file='salida/Datos_Grafica_RonchiComp.txt', status='replace')
         write(30,*) 'set term qt'
         write(30,*) 'set terminal qt font "Monaco,12"'
         write(30,*) 'set xlabel "eje x (cm)"'
         write(30,*) 'set ylabel "eje y (cm)"'
         write(30,*) 'set size ratio 1'
         write(30,*) trim(texto_titulo)
         write(30,*) 'set grid'
         write(30,*) 'plot "salida/ronchigrama_comp.txt" ls 0 lc 16 notitle'
        close(30)
        call system('gnuplot -p salida/Datos_Grafica_RonchiComp.txt')
    endsubroutine grafica_completo_bin

    subroutine png_bin(Valor_rc_str,Valor_k_str)
        implicit none
        character(len=72), intent(in) :: Valor_rc_str, Valor_k_str
        character(len=72) :: Valor_z_str
        character(len=200) :: texto_titulo,url_plantilla,archivo_datosgnuplot,comando_sistema
        
        write(Valor_z_str, '(F12.8)') setup_global%z0  
        
        texto_titulo = 'set title "z_0=' // trim(adjustl(Valor_z_str)) //', k=' // trim(adjustl(Valor_k_str)) // &
        ' y rc=' // trim(adjustl(Valor_rc_str)) // '"'

        url_plantilla = '/Users/berenicecortes/Desktop/carpeta_de_carpetas_plantillas/espejoresumen8rc9581k-098'

        archivo_datosgnuplot= trim(url_plantilla)//'/Datos_PNG_RonchiComp.txt'

        open(unit=30, file=trim(archivo_datosgnuplot), status='replace')
            write(30,*) 'set terminal pngcairo size 800,800 background "white"'
            write(30,*) 'set output "'//trim(url_plantilla)//'/imagen_ronchi_simu.png"'
            write(30,*) 'set size ratio 1'
            write(30,*) trim(texto_titulo)
            ! Ocultar todos los elementos decorativos
            write(30,*) 'unset key'         ! Oculta la leyenda
            write(30,*) 'unset tics'        ! Oculta las marcas de graduación/números de los ejes
            write(30,*) 'unset border'      ! Oculta el recuadro exterior
            write(30,*) 'unset colorbox'    ! Oculta la barra de escala de color (paleta de grises)
            write(30,*) 'set palette gray'
            ! write(30,*) 'set lmargin 0'
            ! write(30,*) 'set rmargin 0'
            ! write(30,*) 'set tmargin 0'
            ! write(30,*) 'set bmargin 0'
            write(30,*) 'plot "salida/ronchigrama_comp.txt" ls 0 lc 16 notitle'
            write(30,*) 'set output'
        close(30)

        comando_sistema = 'gnuplot -p "' // trim(archivo_datosgnuplot) // '"'
        call system(trim(comando_sistema))
    endsubroutine png_bin

    subroutine grafica_completo_cos(Valor_rc_str,Valor_k_str)
        implicit none
        character(len=72), intent(in) :: Valor_rc_str, Valor_k_str
        character(len=72) :: Valor_z_str
        character(len=200) :: texto_titulo
        
        write(Valor_z_str, '(F12.8)') setup_global%z0  
        
        texto_titulo = 'set title "z_0=' // trim(adjustl(Valor_z_str)) //', k=' // trim(adjustl(Valor_k_str)) // &
        ' y rc=' // trim(adjustl(Valor_rc_str)) // '"'

        open(unit=30, file='salida/Datos_Grafica_RonchiComp.txt', status='replace')
         write(30,*) 'set term qt'
         write(30,*) 'set terminal qt font "Monaco,12"'
         write(30,*) 'set xlabel "eje x (cm)"'
         write(30,*) 'set ylabel "eje y (cm)"'
         write(30,*) 'set size ratio 1'
         write(30,*) trim(texto_titulo)
         write(30,*) 'set grid'
         write(30,*) 'set palette gray'
         write(30,*) 'set cblabel "Intensidad (z)"'
         write(30,*) 'set colorbox'
         write(30,*) 'unset key'
         write(30,*) 'plot "salida/ronchigrama_comp.txt" using 1:2:3 with points palette pt 7 ps 1 notitle'
        close(30)
        call system('gnuplot -p salida/Datos_Grafica_RonchiComp.txt')
    endsubroutine grafica_completo_cos

    subroutine png_cos(Valor_rc_str,Valor_k_str)
        implicit none
        character(len=72), intent(in) :: Valor_rc_str, Valor_k_str
        character(len=72) :: Valor_z_str, name_image
        character(len=200) :: texto_titulo,archivo_datosgnuplot,comando_sistema
        
        write(Valor_z_str, '(F12.8)') setup_global%z0  
        
        texto_titulo = 'set title "z_0=' // trim(adjustl(Valor_z_str)) //', k=' // trim(adjustl(Valor_k_str)) // &
        ' y rc=' // trim(adjustl(Valor_rc_str)) // '"'

        ! url_plantilla = '/Users/berenicecortes/Desktop/carpeta_de_carpetas_plantillas/espejoresumen8rc9581k-098'
        
        open(unit=30, file=trim(ruta%rutaruta)//'/ruta.txt', status='old', action='read')
         read(30,'(A)') name_image
        close(30)

        archivo_datosgnuplot= trim(ruta%rutaruta)//'/Datos_PNG_RonchiComp.txt'

        open(unit=30, file=trim(archivo_datosgnuplot), status='replace')
            write(30,*) 'set terminal pngcairo size 800,800 background "white"'
            write(30,*) 'set output "'//trim(ruta%rutaruta)//'/'//trim(name_image)//'.png"'
            write(30,*) 'set size ratio 1'
            write(30,*) trim(texto_titulo)
            ! Ocultar todos los elementos decorativos
            write(30,*) 'unset key'         ! Oculta la leyenda
            write(30,*) 'unset tics'        ! Oculta las marcas de graduación/números de los ejes
            write(30,*) 'unset border'      ! Oculta el recuadro exterior
            write(30,*) 'unset colorbox'    ! Oculta la barra de escala de color (paleta de grises)
            write(30,*) 'set palette gray'
            ! write(30,*) 'set lmargin 0'
            ! write(30,*) 'set rmargin 0'
            ! write(30,*) 'set tmargin 0'
            ! write(30,*) 'set bmargin 0'
            write(30,*) 'plot "salida/ronchigrama_comp.txt" using 1:2:3 with points palette pt 7 ps 1 notitle'
            write(30,*) 'set output'
        close(30)

        comando_sistema = 'gnuplot -p "' // trim(archivo_datosgnuplot) // '"'
        call system(trim(comando_sistema))
    endsubroutine png_cos

    !Calculos

    subroutine reordenar_trenza(arreglo)
        implicit none
        real(dp), intent(inout) :: arreglo(:,:)
        real(dp), allocatable :: nuevo(:,:)
        integer :: n, centro, i, desplazamiento, signo

        n = size(arreglo)/2
        centro = (n + 1)/2

        allocate(nuevo(n,2))

        ! 1. La primera posición del nuevo es el centro del arreglo
        nuevo(1,1) = arreglo(centro,1)
        nuevo(1,2) = arreglo(centro,2)

        ! 2. Llenamos el resto alternando derecha e izquierda
        signo = 1            ! Empieza hacia la derecha (+1)
        desplazamiento = 1    ! Distancia al centro

        do i = 2, n
            ! Calculamos el índice del arreglo que queremos tomar
            ! Si i es par, vamos a la derecha. Si es impar, a la izquierda.
            if (mod(i, 2) == 0) then
                nuevo(i,1) = arreglo(centro + desplazamiento,1)
                nuevo(i,2) = arreglo(centro + desplazamiento,2)
            else
                nuevo(i,1) = arreglo(centro - desplazamiento,1)
                nuevo(i,2) = arreglo(centro - desplazamiento,2)
                desplazamiento = desplazamiento + 1 ! Aumentamos la distancia tras un par Izq/Der
            end if
        end do

        !  open(10,file="ver_trenza_mod.txt",status="replace",action="write")
        !  do i = 1, 2*setup_global%np+1
        !     write(10,'(F20.16,F20.16)') nuevo(i,1), nuevo(i,2)
        !  end do
        ! close(10)

        arreglo=nuevo
        deallocate(nuevo)
    end subroutine reordenar_trenza

    subroutine dif_cuadrados(arreglo_base,arreglo_iterado,sumatoria)
        implicit none
        real(dp), intent(in) :: arreglo_base(:,:), arreglo_iterado(:,:)
        real(dp), intent(out) ::  sumatoria
        real(dp) :: y1,y2
        integer :: i

        sumatoria=0.0_dp
        !open(40,file="Sim1.txt",status='old',action='read')
        !open(41,file="Sim2.txt",status='old',action='read')
        do i = 1, 2*setup_global%np+1
            y1= arreglo_base(i,2); y2 = arreglo_iterado(i,2)
            sumatoria = sumatoria + (y2-y1)**2
        end do
        !close(40)
        !close(41)
        
    end subroutine dif_cuadrados

end module mod_sencillo_fis