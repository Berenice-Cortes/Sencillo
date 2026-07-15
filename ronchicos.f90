program sencillo
    use mod_sencillo_fis
    implicit none
    real(dp) :: rc,k
    integer :: cantidad_decimr,cantidad_decimk, valores(8)
    character(len=64) :: formato_dinamico
    character(len=4)  :: c_dec_strr,c_dec_strk
    character(len=72) :: Valor_rc_str, Valor_k_str
    integer(8) :: count_inicio, count_final, count_rate
    real(dp)   :: tiempo_real
    real(dp) :: t_inicial, t_final, tiempo
    integer :: ierr

    call system_clock(count_inicio, count_rate); call cpu_time(t_inicial); call date_and_time(values=valores)

    call rutas_carpetas()!Modificar para poder introducir y crear el archivo url carpetas después

    call execute_command_line("nano entrada/datos.txt", wait=.true., exitstat=ierr)
    
    call leer_parametros_simulacion() !Segunda fase hacer que se introduzca los valores desde la
    ! terminal y pedir la modificación, si no evitar eso. Registrar los parametros. Devolver los parametros en la terminal.

    print*,setup_global%di,setup_global%nlp,setup_global%z0,setup_global%alfa,setup_global%beta,setup_global%gamma,&
        &setup_global%np,setup_global%phi
    
    allocate(val_sim1(2*setup_global%np+1,2),val_sim2(2*setup_global%np+1,2)) ! Esto es así hasta ahora porque es sim contra sim

    write(*,'(A)') 'Escriba el valor de Rc'
    read(*,*) rc
    write(*,'(A)') 'Escriba el valor de K'
    read(*,*) k

    open(12,file='entrada/decim_simulacion.txt',status='old',action='read')
        read(12,*);read(12,*) cantidad_decimr;
        read(12,*);read(12,*) cantidad_decimk;
    close(12)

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
     write(51,'(4X,A)') "Parámetros simulación:"
     write(51,formato_dinamico) "valor de Rc=",rc,", valor de k=",k
     write(51,'(2X,A,I0,A,I0)') "Cantidad de decimales: decimales para r=",cantidad_decimr,", decimales para k=", cantidad_decimk
    close(51) 

    call ronchigrama_simulado_cos(rc,k) !Tal vez después cambiar a arreglo para estos parametros
    
    write(Valor_rc_str, '(F14.8)') rc; write(Valor_k_str, '(F12.8)') k
    call grafica_completo_cos(Valor_rc_str,Valor_k_str)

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