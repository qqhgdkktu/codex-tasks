E=ellinit([0,601,0,-4469256,2857971600]);
P=[0,53460];
forprime(p=13,2000000,print(p," ",ellorder(ellinit(E,p),P)));
