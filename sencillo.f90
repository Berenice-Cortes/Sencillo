program sencillo
    use mod_sencillo_fis
    implicit none
    real(dp) :: rc,k,sumacua,sum_min,k0,rc0,Delta_k,Delta_r,rc_asc,k_asc
    integer :: Num_Val_k_Probar,Num_Val_r_Probar,pasok,pasor,ir,ik
    character(len=20) :: Nombre_Archivo
    
    Nombre_Archivo='sim1.txt'
    call leer_parametros_simulacion()
        allocate(val_sim1(2*setup_global%np+1,2),val_sim2(2*setup_global%np+1,2))
    call numero_azar(rc,k)
    !Registrar numero al azar
    call ronchigrama_simulado_bin(rc,k)
    call grafica_completo(rc,k)
    call fila_diam_ronchigrama_simulado_cos(rc,k,Nombre_Archivo,val_sim1)

    ! i=0; 
    sum_min=1000000.0_dp

    Nombre_Archivo='sim2.txt'
    k0=-1.5d0;Delta_k=0.1d0; Num_Val_k_Probar=3;pasok=1
    rc0=97.0d0;Delta_r=0.1d0;Num_Val_r_Probar=3;pasor=1
    do ir = 0,Num_Val_r_Probar,pasor
    do ik = 0,Num_Val_k_Probar,pasok
        rc = rc0 + dfloat(ir)*Delta_r; k = k0 + dfloat(ik)*Delta_k
        call fila_diam_ronchigrama_simulado_cos(rc,k,Nombre_Archivo,val_sim2)
        write(*,*) "VALORES DE SIM2"
        ! write(25,*) val_sim1(:,2)
        ! write(26,*) val_sim2(:,2)
        call dif_cuadrados(val_sim1,val_sim2,sumacua)
        WRITE(18,*) rc,k,sumacua
        if(sumacua<sum_min) then 
            rc_asc=rc; k_asc=k; sum_min=sumacua
        endif
    end do
    end do 
    ! !call registro de rc y k optimos
    write(*,*) rc_asc, k_asc, sum_min
    call ronchigrama_simulado_bin(rc_asc,k_asc)
    call grafica_completo(rc_asc,k_asc)
    ! call grafica_compar(rc_asc,k_asc)

    deallocate(val_sim1,val_sim2)

end program sencillo