"""Проверка двух явных рядов. Только стандартная библиотека Python.
Хвост оценивается аналитически; Decimal вычисляет числа с запасом точности,
но не является сертификатом направленного округления.
"""
from decimal import Decimal as D, localcontext, getcontext

def atan_small(x):
    term = x
    total = D(0)
    n = 0
    eps = D(10) ** (-(getcontext().prec + 4))
    while abs(term / (2*n+1)) > eps:
        total += term / (2*n+1)
        term *= -x*x
        n += 1
    return total

def coefficient(n, a):
    """[z^n] exp(a asin z), вещественное конечное произведение."""
    v = D(1) if n % 2 == 0 else a
    j = n % 2
    while j < n:
        v *= (a*a+j*j) / ((j+1)*(j+2))
        j += 2
    return v

def run(N, precision):
    with localcontext() as ctx:
        ctx.prec = precision
        pi = 16*atan_small(D(1)/5)-4*atan_small(D(1)/239)
        beta = atan_small(1/pi)
        h = (-1+beta/pi).exp()/(1+pi*pi).sqrt()
        d0 = (pi/h-pi*pi-3)/(1+pi*pi)
        s = D(0)
        direct = d0
        for n in range(1,N+1):
            direct -= coefficient(n,D(n)/pi)*h**n/(n+1)
            s += coefficient(n-1,D(n)/pi)*h**n/n
        indirect = (pi*(1-s*s).sqrt()/s-pi*pi-2)/(1+pi*pi)
        rho = 1/(pi*D(1).exp().sqrt())
        direct_tail = rho**(N+1)/((N+2)*(1-rho))
        s_tail = (pi/(1+pi*pi).sqrt())*rho**(N+1)/((N+1)*(1-rho))
        indirect_lower = (pi*(1-(s+s_tail)**2).sqrt()/(s+s_tail)-pi*pi-2)/(1+pi*pi)
        return direct,direct_tail,indirect,indirect_lower,h

if __name__ == "__main__":
    for N in (5,10,20,40):
        d,tail,other,lo,h = run(N,90)
        d2,*_ = run(N,60)
        with localcontext() as ctx:
            ctx.prec = 85
            assert abs(d-d2) < D('1e-55')
            assert d-tail <= other and lo <= d
            assert tail > 0
            print(f"N={N:2d}  S_N={d:.40f}  tail<={tail:.4E}")
    print("q =",h)
    print("Два ряда согласуются; проверка при 60 и 90 знаках пройдена.")
