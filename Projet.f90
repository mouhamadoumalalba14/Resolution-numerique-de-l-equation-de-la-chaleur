module parametre
integer, parameter::n=2 
integer, parameter::m=30
integer, parameter::ns=2 
integer, parameter::nmax=10000
real*8,parameter::epsi=1d-8
real*8,parameter:: tau=1./(2*(n+1)**2)
end module parametre


module fonction
contains
real*8 function f(x) ! second membre du probleme elliptique
real*8::x
f=2
end function
real*8 function fp(x) ! derivee pour la méthode de Newton
real*8::x
fp=-exp(-x)-1
end function
real*8 function c(x) ! coefficient du terme d'ordre 0
real*8::x
c=0
end function
real*8 function g(t,x) ! Second membre de l'équation de la chaleur
real*8::t,x
g=exp(-t)*(2-x*(1-x))
end function
real*8 function u0(x)
real*8::x
u0=x*(1-x)
end function
end module fonction


module LinearSolve
use parametre
use fonction
contains
subroutine gpc(A, b, x)
real*8,dimension(n,n)::A
real*8,dimension(n)::b, x, r
real*8::alpha
integer::k
k=0
x=0.0d0
r=b
write(*,*)'Donner la valeur de alpha'
read(*,*)alpha
do while(sqrt(dot_product(r,r)) .gt. epsi)
x=x+alpha*r
r=b-matmul(A,x)
k=k+1
end do
write(*,*)'le nombre est',k,'iteration'
end subroutine

subroutine gpo(A, b, x0)
real*8,dimension(n,n)::A
real*8,dimension(n)::b, x0, r
real*8::alpha
integer::k
k=0
x0=0.0d0
r=b
do while(sqrt(dot_product(r,r)) .gt. epsi)
alpha = dot_product(r,r)/dot_product(matmul(A,r),r)
x0=x0+alpha*r
r=b-matmul(A,x0)
k=k+1
end do
write(*,*)'le nombre est',k,'iteration'
end subroutine

subroutine g_conj(A, b, x)
real*8,dimension(n,n)::A
real*8,dimension(n)::b, x, r, d, Ad
real*8::alpha, beta, nrm_r2
integer::k
k=0
x=0.0d0
r=b
d=r
nrm_r2 = dot_product(r,r)
do while(sqrt(nrm_r2) .gt. epsi)
Ad= matmul(A,d)
alpha = dot_product(r,d)/dot_product(d,Ad)
x=x+alpha*d
r=r-alpha*Ad
beta = -dot_product(r,Ad)/dot_product(d,Ad)
d=r+beta*d
nrm_r2=dot_product(r,r)
k=k+1
end do
write(*,*)'methode gradient conjugué : on a',k,'iteration'
end subroutine

!Construction de la matrice obtenu par discrétisation de l'edp elliptique 1D
subroutine matrice(A,b)
real*8,dimension(n,n)::A
real*8,dimension(n)::b
real*8::h
h=1.0/(n+1)
A=0.0d0
do  i=1,n
A(i,i)=2+c(i*h)*h**2
if (i .lt. n) then
A(i,i+1)=-1
A(i+1,i)=-1
end if
b(i)=f(i*h)
end do
A=(1/h**2)*A
end subroutine
end module LinearSolve



!=======================================================================
! MODULE CHALEUR_EF - Équation de la chaleur 1D par éléments finis
! Version structurée et corrigée
!=======================================================================

module chaleur_EF
    use parametre
    use fonction
    use LinearSolve
    implicit none
    
contains

!=======================================================================
! 1. FONCTIONS DE FORME LINÉAIRES 1D (L2SHAP)
!=======================================================================

SUBROUTINE L2SHAP (X1,X2,S,SHAPE,DADL,DADG,DET,IOPT,IERR)
    IMPLICIT REAL*8 (A-H,O-Z)
    DIMENSION X1(2),X2(2),SHAPE(2),DADL(2),DADG(2)
    
    INTEGER :: IELT, IERR, IOPT, IOPTL
    REAL*8 :: SM, SP, DXDL, DYDL, DET
    
    IELT = 2
    IERR = 0
    SM   = 1.D0 - S
    SP   = 1.D0 + S
    IF (IOPT .GT. 0) GO TO 10
    
    ! Shape functions
    SHAPE(1) = .5D0*SM
    SHAPE(2) = .5D0*SP
    
    ! Local derivatives
10  IOPTL = IABS(IOPT)
    DADL(1)  = -.5D0
    DADL(2)  =  .5D0
    IF (IOPTL .EQ. 1) RETURN
    
    ! Evaluate the Jacobian matrix
    DXDL = -.5D0*X1(1) + .5D0*X1(2)
    DYDL = -.5D0*X2(1) + .5D0*X2(2)
    
    ! Evaluate determinant for element
    DET = SQRT ( DXDL*DXDL + DYDL*DYDL)
    
    ! Check Jacobian
    IF (DET .LE. 1.d-12) GO TO 20
    IF (IOPTL .EQ. 2) RETURN
    
    ! Global derivatives
    DADG(1) = -.5D0/DET
    DADG(2) =  .5D0/DET
    RETURN
    
20  IERR = 1
END SUBROUTINE L2SHAP

!=======================================================================
! 2. MATRICE DE MASSE ÉLÉMENTAIRE
!=======================================================================

subroutine ematr_masse(xa, xb, me)
    implicit none
    real*8, intent(in) :: xa, xb
    real*8, intent(out) :: me(2,2)
    real*8 :: l
    
    l = xb - xa
    me(1,1) = 2.0d0 * l / 6.0d0
    me(1,2) = 1.0d0 * l / 6.0d0
    me(2,1) = 1.0d0 * l / 6.0d0
    me(2,2) = 2.0d0 * l / 6.0d0
end subroutine ematr_masse


!=======================================================================
! 3. MATRICE DE RIGIDITÉ ÉLÉMENTAIRE
!=======================================================================

subroutine ematr_rigidite(xa, xb, ke)
    implicit none
    real*8, intent(in) :: xa, xb
    real*8, intent(out) :: ke(2,2)
    real*8 :: l
    
    l = xb - xa
    ke(1,1) = 1.0d0 / l
    ke(1,2) = -1.0d0 / l
    ke(2,1) = -1.0d0 / l
    ke(2,2) = 1.0d0 / l
end subroutine ematr_rigidite


!=======================================================================
! 4. SECOND MEMBRE ÉLÉMENTAIRE (SOURCE)
!=======================================================================

subroutine ematr_source(xa, xb, t, fe)
    implicit none
    real*8, intent(in) :: xa, xb, t
    real*8, intent(out) :: fe(2)
    real*8 :: l, g_left, g_right
    
    l = xb - xa
    g_left = g(t, xa)
    g_right = g(t, xb)
    
    ! Intégration par la formule des trapèzes pondérée
    fe(1) = l / 6.0d0 * (2.0d0 * g_left + g_right)
    fe(2) = l / 6.0d0 * (g_left + 2.0d0 * g_right)
end subroutine ematr_source


!=======================================================================
! 5. ASSEMBLAGE GLOBAL (Version corrigée)
!=======================================================================

subroutine assemat(me, ke, fe, i, MatMasse, MatRigidite, VectF)
    use parametre
    implicit none
    
    real*8, intent(in) :: me(2,2), ke(2,2), fe(2)
    integer, intent(in) :: i
    real*8, intent(inout) :: MatMasse(n,n), MatRigidite(n,n), VectF(n)
    
    integer :: g1, g2   ! Numéros globaux dans la matrice (exclut les bords)
    
    ! Conversion : les nœuds de bord (1 et n+2) sont exclus
    g1 = i - 1
    g2 = i
    
    ! Assemblage pour le premier nœud (g1)
    if (g1 >= 1 .and. g1 <= n) then
        MatMasse(g1,g1) = MatMasse(g1,g1) + me(1,1)
        MatRigidite(g1,g1) = MatRigidite(g1,g1) + ke(1,1)
        VectF(g1) = VectF(g1) + fe(1)
        
        ! Assemblage avec le deuxième nœud
        if (g2 >= 1 .and. g2 <= n) then
            MatMasse(g1,g2) = MatMasse(g1,g2) + me(1,2)
            MatMasse(g2,g1) = MatMasse(g2,g1) + me(2,1)
            MatRigidite(g1,g2) = MatRigidite(g1,g2) + ke(1,2)
            MatRigidite(g2,g1) = MatRigidite(g2,g1) + ke(2,1)
        end if
    end if
    
    ! Assemblage pour le deuxième nœud (g2)
    if (g2 >= 1 .and. g2 <= n) then
        MatMasse(g2,g2) = MatMasse(g2,g2) + me(2,2)
        MatRigidite(g2,g2) = MatRigidite(g2,g2) + ke(2,2)
        VectF(g2) = VectF(g2) + fe(2)
    end if
    
end subroutine assemat
!=======================================================================
! 6. MATRIGRID : Calcule M, K et F à un instant t donné
!=======================================================================

subroutine matrigrid_chaleur(MatMasse, MatRigidite, VectF, t)
    use parametre
    use fonction
    implicit none
    
    real*8, intent(out) :: MatMasse(n,n), MatRigidite(n,n)
    real*8, intent(out) :: VectF(n)
    real*8, intent(in)  :: t
    
    real*8 :: h, xa, xb, me(2,2), ke(2,2), fe(2)
    integer :: i
    
    h = 1.0d0/(n+1)
    MatMasse = 0.0d0
    MatRigidite = 0.0d0
    VectF = 0.0d0
    
    do i = 1, n+1
        xa = (i-1) * h
        xb = i * h
        
        call ematr_masse(xa, xb, me)
        call ematr_rigidite(xa, xb, ke)
        call ematr_source(xa, xb, t, fe)
        
        call assemat(me, ke, fe, i, MatMasse, MatRigidite, VectF)
    end do
    
end subroutine matrigrid_chaleur

!=======================================================================
! 7. RÉSOLUTION DE L'ÉQUATION DE LA CHALEUR
!=======================================================================

subroutine res_chaleur_EF(u, theta)
    use parametre
    use fonction
    use LinearSolve
    implicit none
    
    real*8, dimension(n), intent(out) :: u
    real*8, intent(in) :: theta
    
    real*8, dimension(n)   :: u_n, u_np1, b, F_n, F_np1
    real*8, dimension(n,n) :: MatMasse, MatRigidite, A, Bmat
    real*8 :: h, x, t
    integer :: i, it
    
    h = 1.0d0/(n+1)
    
    ! Condition initiale
    do i = 1, n
        x = i * h
        u_n(i) = u0(x)
        u(i) = u_n(i)
    end do
    
    ! Construction des matrices constantes (une seule fois)
    call matrigrid_chaleur(MatMasse, MatRigidite, F_n, 0.0d0)
    
    ! Matrices du theta-schema
    A = MatMasse + theta * tau * MatRigidite
    Bmat = MatMasse - (1.0d0 - theta) * tau * MatRigidite
    
    ! Ouverture du fichier de résultats
    open(12, file='resultat_EF.dat', status='replace')
    
    ! Sauvegarde de la condition initiale
    do i = 1, n
        x = i * h
        write(12,*) 0.0d0, x, u_n(i)
    end do
    
    ! Boucle temporelle
    do it = 1, m
        t = (it-1) * tau
        
        ! Calcul des sources aux temps t et t+tau
        call matrigrid_chaleur(MatMasse, MatRigidite, F_n, t)
        call matrigrid_chaleur(MatMasse, MatRigidite, F_np1, t+tau)
        
        ! Construction du second membre
        b = matmul(Bmat, u_n) + tau * (theta * F_np1 + (1.0d0 - theta) * F_n)
        
        ! Résolution par gradient conjugué
        call g_conj(A, b, u_np1)
        
        ! Mise à jour
        u_n = u_np1
        u = u_np1
        
        ! Sauvegarde des résultats
        do i = 1, n
            x = i * h
            write(12,*) t+tau, x, u_np1(i)
        end do
        
        ! Affichage de la progression
        if (mod(it, max(1, m/10)) == 0 .or. it == m) then
            write(*,*) 'Pas de temps : ', it, ' / ', m
        end if
    end do
    
    close(12)
    write(*,*) 'Simulation terminee. Resultats dans resultat_EF.dat'
    
end subroutine res_chaleur_EF

end module chaleur_EF

!=======================================================================
! PROGRAMME DE TEST POUR L'EQUATION DE LA CHALEUR - ELEMENTS FINIS 1D
!=======================================================================

program test_chaleur_EF
    use parametre
    use chaleur_EF
    implicit none
    
    real*8, dimension(n) :: u_final
    real*8 :: theta
    real*8 :: h, x, u_exacte, erreur_L2
    integer :: i
    
    ! Paramètres du schéma
    theta = 0.5d0     ! Crank-Nicolson (recommandé)
    ! theta = 1.0d0   ! Schéma implicite
    ! theta = 0.0d0   ! Schéma explicite (instable pour tau > h²/2)
    
    write(*,*) '=========================================================='
    write(*,*) 'EQUATION DE LA CHALEUR - ELEMENTS FINIS 1D'
    write(*,*) '=========================================================='
    write(*,*) 'n            = ', n
    write(*,*) 'm            = ', m
    write(*,*) 'tau          = ', tau
    write(*,*) 'theta        = ', theta
    write(*,*) 'Temps final  = ', m * tau
    write(*,*) ''
    write(*,*) 'Solution exacte finale : u(x,t) = exp(-t) * x * (1-x)'
    write(*,*) '=========================================================='
    write(*,*) ''
    
    ! Résolution
    call res_chaleur_EF(u_final, theta)
    
    ! Calcul de l'erreur L2
    h = 1.0d0/(n+1)
    erreur_L2 = 0.0d0
    
    write(*,*) ''
    write(*,*) 'RESULTATS AU TEMPS FINAL (t = ', m*tau, ')'
    write(*,*) '----------------------------------------------------------'
    write(*,*) '      x           u_numerique        u_exacte        erreur'
    write(*,*) '----------------------------------------------------------'
    
    do i = 1, n
        x = i * h
        u_exacte = exp(-m*tau) * x * (1.0d0 - x)
        write(*,*) x, u_final(i), u_exacte, abs(u_final(i) - u_exacte)
        erreur_L2 = erreur_L2 + (u_final(i) - u_exacte)**2 * h
    end do
    
    erreur_L2 = sqrt(erreur_L2)
    write(*,*) '----------------------------------------------------------'
    write(*,*) 'Erreur L2 = ', erreur_L2
    write(*,*) ''
    write(*,*) '=========================================================='
    write(*,*) 'FIN DU TEST'
    write(*,*) '=========================================================='
    
end program test_chaleur_EF