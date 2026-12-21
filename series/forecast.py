"""Vary K, refit the drift through orders 19, 21 and 23, forecast 24 and 25."""
from crossing import HERE, mp, coefficients, corrected, moments, slopes, two_orders


def forecast(c,k):
    q=slopes(c,k,23)
    def residual(w):
        x,y,z=(mp.power(i,-w) for i in (19,21,23))
        return (q[19]-q[21])/(x-y)-(q[21]-q[23])/(y-z)
    w=mp.findroot(residual,(mp.mpf('0.3'),mp.mpf('0.8')))
    b=(q[21]-q[23])/(mp.power(21,-w)-mp.power(23,-w))
    a=q[23]-b*mp.power(23,-w)
    s=1+2*sum(moments(c,k,23))
    values=[]
    for j in (24,25):
        qj=a+b*mp.power(j,-w)
        t=-qj*s/(2*j+qj)
        values.append(t)
        s+=2*t
    observed=moments(c,k,25)
    return [k,w,a,*values,*(values[j-24]/observed[j]-1 for j in (24,25))]


if __name__=='__main__':
    c=coefficients(HERE/'order25.csv',3)
    fit=corrected(c,two_orders(c,23),23,2)[0]
    print('K,w,a,pred24,pred25,rel24,rel25')
    for k in (mp.mpf('0.2216'),mp.mpf('0.221654626'),fit,mp.mpf('0.22175')):
        print(','.join(mp.nstr(x,17) for x in forecast(c,k)))

