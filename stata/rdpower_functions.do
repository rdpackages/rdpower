********************************************************************************
* Auxiliary functions for rdpow package
* Authors: Matias D. Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
********************************************************************************
*!version 3.0.1 25-Dec-2026

version 16.0

********************************************************************************
*** Library load check

capture mata: mata drop rdpower_mlib_loaded()
mata:
real scalar rdpower_mlib_loaded()
{
	return(1)
}
mata mosave rdpower_mlib_loaded(), replace
end

********************************************************************************
*** Power function

capture mata: mata drop rdpower_powerfun()
mata:
function rdpower_powerfun(real scalar n,real scalar tau,real scalar stilde,real scalar z)
{
	x = 1-normal(sqrt(n)*tau/stilde+z)+normal(sqrt(n)*tau/stilde-z)
	return(x)
}
mata mosave rdpower_powerfun(), replace
end

********************************************************************************
*** Power function derivative w.r.t n

capture mata: mata drop rdpower_powerfun_dot()
mata:
function rdpower_powerfun_dot(real scalar n,real scalar tau,real scalar stilde,real scalar z)
{
	x = (normalden(sqrt(n)*tau/stilde-z)-normalden(sqrt(n)*tau/stilde+z))*tau/(2*stilde*sqrt(n))
	return(x)
}
mata mosave rdpower_powerfun_dot(), replace
end

********************************************************************************
*** Power function derivative w.r.t tau

capture mata: mata drop rdpower_powerfun_dot_tau()
mata:
function rdpower_powerfun_dot_tau(real scalar n,real scalar tau,real scalar stilde,real scalar z)
{
	x = (normalden(sqrt(n)*tau/stilde-z)-normalden(sqrt(n)*tau/stilde+z))*sqrt(n)/stilde
	return(x)
}
mata mosave rdpower_powerfun_dot_tau(), replace
end


********************************************************************************
*** Safeguarded Newton-Raphson for the positive shift in the power function

capture mata: mata drop rdpower_powerNR_mde()
mata:
void rdpower_powerNR_mde(real scalar n, real scalar tau0, real scalar stilde, real scalar z, real scalar beta)
{
    if (missing((n,tau0,stilde,z,beta)) | n<=0 | stilde<=0) {
        _error(3498,"invalid MDE calculation inputs")
    }
    lo = 0
    hi = (z+10)*stilde/sqrt(n)
    tau = tau0
    if (tau<=lo | tau>=hi) tau = (lo+hi)/2
    for (iter=1; iter<=100; ++iter) {
        power = rdpower_powerfun(n,tau,stilde,z)
        if (abs(power-beta)<=epsilon(1)) break
        if (power<beta) lo = tau
        else hi = tau
        slope = rdpower_powerfun_dot_tau(n,tau,stilde,z)
        candidate = lo
        if (slope>0) candidate = tau-(power-beta)/slope
        if (candidate<=lo | candidate>=hi) candidate = (lo+hi)/2
        if (candidate==tau) break
        tau = candidate
    }
    power = rdpower_powerfun(n,tau,stilde,z)
    if (abs(power-beta)>1e-12) _error(3498,"MDE calculation failed to converge")
    st_numscalar("mde_rdpower",tau)
    st_numscalar("iter_rdpower",iter)
    st_numscalar("powercheck_rdpower",power)
}
mata mosave rdpower_powerNR_mde(), replace
end

********************************************************************************
*** Newton-Raphson for sample size calculation

capture mata: mata drop rdpower_powerNR()
mata:
void rdpower_powerNR(real scalar x0, real scalar tau, real scalar stilde, real scalar z, real scalar beta)
{
    if (missing((x0,tau,stilde,z,beta)) | x0<=0 | stilde<=0) {
        _error(3498,"invalid sample size calculation inputs")
    }
    if (tau==0) {
        st_numscalar("m_rdpower",.)
        st_numscalar("iter_rdpower",0)
        st_numscalar("powercheck_rdpower",.)
        return
    }

    iter = 0
    x = x0
    while (iter<100) {
        ++iter
        slope = rdpower_powerfun_dot(x,tau,stilde,z)
        power = rdpower_powerfun(x,tau,stilde,z)
        if (slope<.00001) {
            if (power<=beta) x = 1.2*x
            else x = .8*x
            continue
        }
        x1 = x-(power-beta)/slope
        k = 1
        while (x1<2 & iter<100) {
            x1 = x-k*(power-beta)/slope
            k = k/2
            ++iter
        }
        if (x1<2 | x1>=.) break
        check = rdpower_powerfun(x1,tau,stilde,z)
        if (abs(check-beta)<=epsilon(1)) {
            st_numscalar("m_rdpower",ceil(x1))
            st_numscalar("iter_rdpower",iter)
            st_numscalar("powercheck_rdpower",check)
            return
        }
        x = x1
    }
    // A tiny effect can make the sample-size derivative too small everywhere.
    rdpower_powerNR_mde(1,z,1,z,beta)
    m = ceil((st_numscalar("mde_rdpower")*stilde/tau)^2)
    if (m<2) m = 2
    st_numscalar("m_rdpower",m)
    st_numscalar("iter_rdpower",iter+st_numscalar("iter_rdpower"))
}
mata mosave rdpower_powerNR(), replace
end

********************************************************************************
* Build the distribution Mata library. The individual .mo files above are kept
* useful for development, but rdpower.pkg ships lrdpower.mlib.
********************************************************************************
mata: mata mlib create lrdpower, replace
mata: mata mlib add lrdpower rdpower_mlib_loaded() rdpower_powerfun() rdpower_powerfun_dot() rdpower_powerfun_dot_tau() rdpower_powerNR() rdpower_powerNR_mde()
mata: mata mlib index

