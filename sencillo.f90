program sencillo
    use mod_sencillo_fis
    implicit none
    real(dp) :: rc,k,sumacua,sum_min,k0,rc0,Delta_k,Delta_r,rc_asc,k_asc
    integer :: Num_Val_k_Probar,Num_Val_r_Probar,pasok,pasor,ir,ik
    character(len=20) :: Nombre_Archivo

    call rutas_carpetas()!Modificar para poder introducir y crear el archivo url carpetas después
    
    call leer_parametros_simulacion() !Segunda fase hacer que se introduzca los valores desde la
    ! terminal y pedir la modificación, si no evitar eso. Registrar los parametros. Devolver los parametros en la terminal.
    
    allocate(val_sim1(2*setup_global%np+1,2),val_sim2(2*setup_global%np+1,2)) ! Esto es así hasta ahora porque es sim contra sim
    
    call numero_azar(rc,k) !Modifica para que podamos controlar los decimales devueltos. También para saber que forma usar al final
    !La que devuelve todos los parametros, o hacer una que devuelva solo lo que se le sumara el resultado de la subrutina
    
    !Registrar numero al azar en el registro

    call ronchigrama_simulado_bin(rc,k) !Tal vez después cambiar a arreglo para estos parametros
    
    call grafica_completo(rc,k) !Modificar para que el letrero pueda cambiar según la llamada. 

    call fila_diam_ronchigrama_simulado_cos_array(rc,k,val_sim1) !Seleccionar qué forma elegir para la simulación (dos subrutinas de 
    !simulación o una subrutina de simulación y otra de escritura)

    Nombre_Archivo='sim1.txt'
    call fila_diam_ronchigrama_simulado_cos(rc,k,Nombre_Archivo)

    ! i=0; 
    sum_min=1000000.0_dp

    k0=0.0d0;Delta_k=0.1d0; Num_Val_k_Probar=10;pasok=1
    rc0=100.0d0;Delta_r=0.1d0;Num_Val_r_Probar=10;pasor=1 !Lectura en txt datos in. Cambiar nombre de delta a paso y de paso a salto
    !Registro de el paso, la busqueda, el numero de valores buscados.
    do ir = 0,Num_Val_r_Probar,pasor
    do ik = 0,Num_Val_k_Probar,pasok
        rc = rc0 + dfloat(ir)*Delta_r; k = k0 + dfloat(ik)*Delta_k
        call fila_diam_ronchigrama_simulado_cos_array(rc,k,val_sim2)
        ! write(*,*) "VALORES DE SIM2"
        ! write(25,*) val_sim1(:,2)
        ! write(26,*) val_sim2(:,2)
        call dif_cuadrados(val_sim1,val_sim2,sumacua) !Modulo de sumacua. Comparar del centro a los costados
        WRITE(18,*) rc,k,sumacua ! Registro
        if(sumacua<sum_min) then 
            rc_asc=rc; k_asc=k; sum_min=sumacua
        endif
    end do
    end do 
    ! !call registro de rc y k optimos
    write(*,*) rc_asc, k_asc, sum_min
    call ronchigrama_simulado_bin(rc_asc,k_asc)
    call grafica_completo(rc_asc,k_asc)

    Nombre_Archivo='sim2.txt'
    call fila_diam_ronchigrama_simulado_cos(rc_asc,k_asc,Nombre_Archivo)

    call grafica_compar(rc_asc,k_asc) !Modificacioens en los nombres de los ejes.

    deallocate(val_sim1,val_sim2)

    print*, "PROCESO FINALIZADO CON ÉXITO"
    !Registro de tiempo

end program sencillo