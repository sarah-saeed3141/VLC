# Sets
set U;		# Set of users
set W;		# Set of wavelengths per light unit
set AP;		# Set of access points
set L;		# Set of locations

# Parameters
#param NU >=0;  		# Number of users
param UD {U}>0;		# Users distribution
param Pr{l in L,a in AP, w in W}>=0;				    # Received power at location l for a transmitted signal from access point a with wavelength w.	
param P{u in U, a in AP, w in W} = 1e10*Pr[UD[u],a,w];	# reduced matrix of P: Received power for user u for a transmitted signal from access point a with wavelength w.
param N0 = 9.99045000000000e-14*1e10; #2.99713500000000e-14*1e6;#1.73122355575472e-07*1e6; #8.36660026534076e-07*1e6;#1.73122355575472e-07*1e6; #2.99713500000000e-14*1e12;
param sigmar{l in L,a in AP, w in W}>=0;
#param sigma{u in U, a in AP, w in W} = 1e6*1e-2*Pr[UD[u],a,w];#1e12*sigmar[UD[u],a,w]; # Background light noise power at the user
param sigma{u in U, a in AP, w in W} = 1e10*sigmar[UD[u],a,w]; # Background light noise power at the user

param alpha = 1e5;
param beta = 1e5;
param Ru{l in L, a in AP}>0;
param R{u in U, a in AP} = Ru[UD[u],a];

# Variables
var OA{u in U,a in AP,w in W} >=0 binary;	# Optimized Allocation (OA) matrix of users to wavelengths and access points
var gamma{u in U, a in AP, w in W}>=0;		# User's SINR
var Phi{u in U, a in AP, w in W, uu in U, aa in AP}>=0;			# Interference quadratic term linearization variable (how to express connecting 3 and 5 indices)
var Theta{u in U, a in AP, w in W, uu in U, aa in AP}>=0;

# Objectives
maximize SINR: sum{u in U,a in AP,w in W} gamma[u,a,w];

# Cross-multiplied SINR equation(I+N0+Nbn): LHS: first term is interference, second is noise, RHS: signal
s.t. Cons0{u in U, a in AP, w in W}:
sum{uu in U, aa in AP:uu<>u and aa<>a}(P[u,aa,w] - sigma[u,aa,w])* Phi[u,a,w,uu,aa] + N0 * gamma[u,a,w] + sum{aa in AP:aa<>a} gamma[u,a,w] * sigma[u,aa,w] =P[u,a,w]* OA[u,a,w];


#### To linearize Phi=gamma*OA (continuous*binary)
s.t. Cons1a{u in U,uu in U,a in AP,aa in AP,w in W:uu<>u and aa<>a}:
Phi[u,a,w,uu,aa]<=alpha*OA[uu,aa,w];

s.t. Cons1b{u in U, uu in U, a in AP,aa in AP,w in W:uu<>u and aa<>a}:
Phi[u,a,w,uu,aa]<=gamma[u,a,w];

s.t. Cons1c{u in U, uu in U,a in AP,aa in AP,w in W:uu<>u and aa<>a}:
Phi[u,a,w,uu,aa] >= alpha*OA[uu,aa,w]+ gamma[u,a,w]-alpha;

# Constraints
##### To ensure a wavelength is not allocated more than once
s.t. Cons2{a in AP,w in W}:
sum{u in U}OA[u,a,w]<=1;

##### To ensure a user is allocated EXACTLY one wavelength
s.t. Cons3{u in U}:
sum{a in AP,w in W}OA[u,a,w]<=1;
s.t. Cons3a{u in U}:
sum{a in AP,w in W}OA[u,a,w]>=1;


s.t. Cons4{u in U, a in AP, w in W}: 
gamma[u,a,w] >= 36.3*OA[u,a,w];

s.t. Cons5{a in AP}:
sum{u in U, w in W} OA[u,a,w]*R[u,a]<=10;


