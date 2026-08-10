program sencillo
    use mod_sencillo_fis
    implicit none
    real(dp) :: rc,k,sumacua,sum_min,k0,rc0,paso_k,paso_r,rc_asc,k_asc,min_val_rc,max_val_rc,min_val_k,max_val_k
    integer :: cantidad_decimr,cantidad_decimk, valores(8)
    integer :: Num_Val_k_Probar,Num_Val_r_Probar,saltok,saltor,ir,ik!,i
    character(len=20) :: Nombre_Archivo
    character(len=64) :: formato_dinamico
    character(len=4)  :: c_dec_strr,c_dec_strk
    character(len=72) :: Valor_rc_str, Valor_k_str
    integer(8) :: count_inicio, count_final, count_rate
    real(dp)   :: tiempo_real
    real(dp) :: t_inicial, t_final, tiempo
    call system_clock(count_inicio, count_rate); call cpu_time(t_inicial); call date_and_time(values=valores)

    call rutas_carpetas()!Modificar para poder introducir y crear el archivo url carpetas después
    
    call leer_parametros_simulacion() !Segunda fase hacer que se introduzca los valores desde la
    ! terminal y pedir la modificación, si no evitar eso. Registrar los parametros. Devolver los parametros en la terminal.
    
    allocate(val_sim1(2*setup_global%np+1,2),val_sim2(2*setup_global%np+1,2)) ! Esto es así hasta ahora porque es sim contra sim

    ! cantidad_decim=4
    ! min_val_rc=100.0_dp;max_val_rc=102.0_dp
    ! min_val_k=-3.0_dp;max_val_k=1.5_dp

    open(12,file='entrada/rango_simulacion.txt',status='old',action='read')
        read(12,*);read(12,*) cantidad_decimr;read(12,*);read(12,*);read(12,*) min_val_rc,max_val_rc;
        read(12,*);read(12,*) cantidad_decimk;read(12,*);read(12,*) min_val_k,max_val_k
    close(12)

    rc = func_param_azar(cantidad_decimr, min_val_rc, max_val_rc)
    k  = func_param_azar(cantidad_decimk, min_val_k, max_val_k)

    !Registrar numero al azar en el registro
    write(c_dec_strr, '(I0)') cantidad_decimr; write(c_dec_strk, '(I0)') cantidad_decimk
    formato_dinamico = '(2X,A, F10.' // trim(c_dec_strr) // ',A, F10.' // trim(c_dec_strk) // ')'

    open(unit=51, file='salida/registro.txt', status='unknown', position='append') 
     write(51, '(A, I4.4, "/", I2.2, "/", I2.2, " ", I2.2, ":", I2.2, ":", I2.2)') &
        "Registro realizado el: ", valores(1),valores(2), valores(3),valores(5),valores(6),valores(7)
     write(51,'(4X,A)') "Datos:"
     write(51,'(2X,A)') "di,nlp,z0,alfa,beta,gama,phi,np:"
     write(51,'(2X,F10.8,F10.4,F10.4,F10.4,F10.4,F10.4,F10.4,I6.4)') setup_global%di,setup_global%nlp,setup_global%z0, &
        setup_global%alfa,setup_global%beta,setup_global%gamma,setup_global%phi,setup_global%np
     write(51,'(4X,A)') "Parámetros secretos:"
     write(51,formato_dinamico) "valor de Rc=",rc,", valor de k=",k
     write(51,'(2X,A,I0,A,I0)') "Cantidad de decimales: decimales para r=",cantidad_decimr,", decimales para k=", cantidad_decimk
    close(51) 

    call ronchigrama_simulado_bin(rc,k) !Tal vez después cambiar a arreglo para estos parametros

    write(Valor_rc_str, '(A)') 'Desconocido'; write(Valor_k_str, '(A)') 'Desconocido'
    call grafica_completo(Valor_rc_str,Valor_k_str) 
    
    call fila_diam_ronchigrama_simulado_cos_array(rc,k,val_sim1) !Seleccionar qué forma elegir para la simulación (dos subrutinas de 
    !simulación o una subrutina de simulación y otra de escritura)

    !Subrutina para ronchigrama cos binario (revisar si funciona comparando uno a uno binario)
    
    !Poner aquí de la subrutina que tome val_sim1, (tamaño del arreglo), encontrar maximos y minimos, encontrar el promedio de la 
    !irradiancia, Salen la lista de estos puntos medios (menos orillas). Dos vertientes: comparar solo los puntos de las orillas o 
    !calcular el tamaño de las franjas


    !Nueva carpeta: para binarizar una imagen.

    call reordenar_trenza(val_sim1)

    ! open(10,file="ver_trenza.txt",status="replace",action="write")
    !  do i = 1, 2*setup_global%np+1
    !     write(10,'(F20.16,F20.16)') val_sim1(i,1), val_sim1(i,2)
    !  end do
    ! close(10)

    Nombre_Archivo='salida/sim1.txt'
    call fila_diam_ronchigrama_simulado_cos(rc,k,Nombre_Archivo)

    ! i=0; 
    sum_min=1000000.0_dp

    open(13,file='entrada/rango_busq.txt',status='old',action='read')
     read(13,*)
     read(13,*) rc0,paso_r,Num_Val_r_Probar,saltor
     read(13,*) 
     read(13,*) k0,paso_k,Num_Val_k_Probar,saltok
    close(13)

    !Registro de el paso, la busqueda, el numero de valores buscados.
    open(unit=51, file='salida/registro.txt', status='unknown', position='append') 
     write(51,'(4X,A)') "Registro de datos de busqueda: "
     write(51,'(2X,A,F12.8,A,F12.8,A,I0,A,I0)') "Valores para Rc: rc_inicial=",rc0,", paso_rc=",paso_r,", cantidad de valores probados="&
     &, Num_Val_r_Probar, ", saltos entre pasos ", saltor
     write(51,'(2X,A,F12.8,A,F12.8,A,I0,A,I0)') "Valores para K: k_inicial=",k0,", paso_k=",paso_k,", cantidad de valores k probados=",&
     & Num_Val_k_Probar, ", saltos entre pasos ", saltok
     write(51,'(2X,A,I0)') "Total de valores a probar ", (Num_Val_r_Probar)*(Num_Val_k_Probar)
    close(51)

    do ir = 0,Num_Val_r_Probar,saltor
    do ik = 0,Num_Val_k_Probar,saltok
        rc = rc0 + dfloat(ir)*paso_r; k = k0 + dfloat(ik)*paso_k

        call fila_diam_ronchigrama_simulado_cos_array(rc,k,val_sim2)
        call reordenar_trenza(val_sim2)
        call dif_cuadrados(val_sim1,val_sim2,sumacua) !Modulo de sumacua. Comparar del centro a los costados
        
        if(sumacua<sum_min) then 
            rc_asc=rc; k_asc=k; sum_min=sumacua
        endif
    end do
    end do 

    open(unit=51, file='salida/registro.txt', status='unknown', position='append') 
     write(51,'(40X,A)') "PARAMETROS OPTIMOS ENCONTRADOS: "
     WRITE(51,'(2X,A, F14.10,A, F16.10,A,F20.16)') "valor de Rc=",rc_asc,", valor de k=",k_asc,&
     &", valor sumacua=", sum_min
    close(51)

    !call registro de rc y k optimos
    write(*,*) rc_asc, k_asc, sum_min
    call ronchigrama_simulado_bin(rc_asc,k_asc)
    
    write(Valor_rc_str, '(F14.8)') rc_asc; write(Valor_k_str, '(F12.8)') k_asc  
    call grafica_completo(Valor_rc_str,Valor_k_str)

    Nombre_Archivo='salida/sim2.txt'
    call fila_diam_ronchigrama_simulado_cos(rc_asc,k_asc,Nombre_Archivo)

    call grafica_compar(rc_asc,k_asc) !Modificacioens en los nombres de los ejes.

    deallocate(val_sim1,val_sim2)

    call cpu_time(t_final); call system_clock(count_final)
    tiempo = t_final - t_inicial; tiempo_real = real(count_final - count_inicio, dp) / real(count_rate, dp)

    open(unit=51, file='salida/registro.txt', status='unknown', position='append') 
     write(51,'(2X,A,F18.10,A)') "Tiempo cpu de ejecucion: ", tiempo, " segundos"
     write(51,'(2X,A,F18.10,A)') "Tiempo real de reloj:", tiempo_real, "segundos"
     call date_and_time(values=valores)
     write(51, '(A, I4.4, "/", I2.2, "/", I2.2, " ", I2.2, ":", I2.2, ":", I2.2)') &
        "Registro terminado el: ", valores(1),valores(2), valores(3),valores(5),valores(6),valores(7)
     WRITE(51,'(A)') "------------------------------------------------------------------------------------------------------------------"
     WRITE(51,'(A)') "------------------------------------------------------------------------------------------------------------------"
    close(51)

    print*, "PROCESO FINALIZADO CON ÉXITO"
end program sencillo