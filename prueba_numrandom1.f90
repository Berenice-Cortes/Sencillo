program name
    use mod_sencillo_fis
    implicit none
    real(dp) :: deci1,deci2,rc,k,rango_in,rango_fn,min_val!,factor_decim
    integer :: cantidad_decim!,i

    min_val=100.0_dp;

    ! call numero_azar(rc,k)
     cantidad_decim=3; !factor_decim=1.0_dp
    ! do i = 1, cantidad_decim
    !    factor_decim=factor_decim*10 
    ! end do

    ! call decimal_azar(decim,deci1,deci2)

    ! write(*,'(A,F20.16)') 'Redondeado Valor de a =', deci1
    ! write(*,'(A,F20.17)') 'Redondeado Valor de b =', deci2

    ! rc= min_val + deci1
    ! k= 0.0_dp + deci2
    
    ! write(*,'(A,F6.2)') 'Valor de Rc=', rc
    ! write(*,'(A,F4.2)') 'Valor de K=', k

    ! rango_in=0.0_dp; rango_fn=2.0_dp

    ! rc = min_val + deci1 * (rango_fn - rango_in)

    ! write(*,'(A,F20.16)') 'Valor de Rc=', rc
    ! write(*,'(A,F20.16)') 'Valor de K=', k

    ! call parameter_azar(decim,100.0_dp,120.0_dp,rc)
    ! call parameter_azar(decim,-3.0_dp,1.5_dp,k)

    rc = func_param_azar(cantidad_decim, 100.0_dp, 120.0_dp)
    k  = func_param_azar(cantidad_decim, -3.0_dp, 1.5_dp)

    write(*,'(A,F20.16)') 'Valor de Rc=', rc
    write(*,'(A,F20.16)') 'Valor de K=', k

end program name