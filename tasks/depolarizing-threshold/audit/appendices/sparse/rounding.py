"""Exact scalar slack checks for the analytic bounds in findings.md."""
from fractions import Fraction as F
if not __debug__:raise SystemExit('Enable assertions')
u=F(1,2**53)
tiny=F('1e-100')
def gamma(n):
    return n*u/(1-n*u)
def bound(name, value, budget):
    assert 0<=value<budget,(name,float(value),float(budget))
    print('%-34s %.7g < %.7g'%(name,float(value),float(budget)))
    return budget
# Complex arithmetic. The loose factor 2 covers summing both componentwise errors.
dot=bound('short complex sums',2*gamma(16+6),F('8e-15'))
xre=bound('vertex real component',56*u+tiny,F('7e-15'))
xc=bound('vertex complex component',F('1.415')*xre+tiny,F('1e-14'))
pr=bound('half sums',xc+2*u+tiny,F('1.1e-14'))
assert F('1.415')**2>2
bound('corner inclusion safety',5*xre+10*u,F('.2')*F('1e-8'))
# q0 is a decimal with exact meaning. Relative error in binary literal <= 1 ulp.
q=F('.22139222')
he=q*F(2,3)*gamma(4)
factor=bound('one qubit factors',2*he+u,F('4e-16'))
prod=bound('product of five',(1+factor)**5*(1+gamma(5))-1,F('3e-15'))
a=2*xc+xc**2+2*gamma(5)*(1+xc)**2
elem=bound('rho summand',a+(1+a)*prod+2*u,F('3e-14'))
rhoentry=bound('rho entry',5*(elem+(1+elem)*gamma(5)),F('2e-13'))
rhoerr=bound('rho Frobenius',32*rhoentry,F('7e-12'))
# Residual norm test repeated up to 7 times, with at most 256 terms per block.
res=F('9e-13')
assert 7*F('1.0001e-25')/(1-gamma(260))<res**2
assert (1+res/(1-u))/(1-dot)<F('1.01')**2
uf=F('5.8')
assert uf**2>32*F('1.01')**2
orth=bound('U*U-I operator',res+dot*uf**2+32*u*2,F('2e-12'))
un=F('1.00001')
assert 1+orth<un**2
eig=bound('rho U-U Lambda operator',res+dot*(1+rhoerr)*uf+gamma(4)*uf*3+rhoerr*un,F('1.5e-11'))
diag=bound('U*rho U-Lambda operator',un*eig+orth*F('1.1'),F('1.8e-11'))
bound('congruence S operator',2*(diag*(1+orth)+F('1.1')*orth),F('1e-10'))
# Weighted columns and the trial Z. D is the mathematical diagonal after the safety shift.
coef=bound('transition coefficient',pr+prod*(1+pr)+3*u,F('2e-14'))
col=bound('transition column',13*coef,F('3e-13'))
assert 13**2>5*32
oneside=dot*6*F('1.0001')
assert (1+col)*un+oneside<F('1.0001')
assert F('4e-8')-F('4e-10')>F('3.9e-8')
scale=bound('reciprocal square root, scaling',gamma(8)*F('1.02'),F('2e-15'))
weighted=bound('unweighted transition error',4*(un**2*col+(1+un)*oneside+scale*2),F('5e-12'))
assert 18/(1-gamma(260))<5**2
assert un**2*4+weighted<F('4.01')
de=bound('error after subtracting W1 Z',weighted*6+dot*F('4.01')*6,F('5e-10'))
loss=bound('loss under inverse',de**2/F('3e-10'),F('8.34e-10'))
# G assembled only in the upper triangle. Diagonal decrements are nonnegative.
pp=bound('p p* entry',2*pr+pr*pr+2*gamma(4),F('3e-14'))
assert (F('1.5')+pp+gamma(3))/(1-gamma(410))<F('1.51')
assembly=bound('G entry incl. pp*',pp+2*gamma(406)*(F('1.51')+F('1.51'))+10*u,F('1e-12'))
assert 4/(1-gamma(3))<F('2.001')**2
assert (F('3.1')+16*F('2.001')**2)*(1+gamma(30))<100
step=bound('Cholesky update entry',2*gamma(6)*(100+F('2.001')**2),F('1e-12'))
norm=bound('Cholesky row normalization',gamma(6)*100+tiny,F('1e-12'))
residual=bound('entry reconstruction',assembly+16*step+norm,F('2e-11'))
row=bound('maximum absolute row sum',16*residual,F('4e-10'))
bound('total loss versus guard',row+loss,F('1e-8'))
# Integer corner test
Q=2**50
assert 2*(2*7+2*32*14)<2000
assert 2000*F('1e-32')*Q**2<Q
assert (4*15+64*192)*192*Q**2<2**127
print('PASS rational margins, including corner')
