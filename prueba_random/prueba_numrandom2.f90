program name
    use mod_sencillo_fis
    implicit none
    real(dp) :: rc,k,min_val_rc,max_val_rc,min_val_k,max_val_k
    integer :: cantidad_decim
    ! integer :: semilla(8) ! El tamaño depende del compilador

    ! semilla = [1, 9, 3, 4, 5, 6, 7, 8]
    ! call random_seed(put=semilla)     
    ! call random_seed()

    cantidad_decim=3
    min_val_rc=100.0_dp;max_val_rc=120.0_dp
    min_val_k=-3.0_dp;max_val_k=1.5_dp

    rc = func_param_azar(cantidad_decim, min_val_rc, max_val_rc)
    k  = func_param_azar(cantidad_decim, min_val_k, max_val_k)

    write(*,'(A,F20.16)') 'Valor de Rc=', rc
    write(*,'(A,F20.16)') 'Valor de K=', k

end program name