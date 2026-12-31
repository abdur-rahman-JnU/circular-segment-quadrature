(* ::Package:: *)

(* ::Input::Initialization:: *)
(* ========================================================================\[Equal]*)(*circular_segment_quadrature_anm.wl*)(*Reference 30-digit Wolfram Mathematica implementation for*)(*"Circular-segment quadrature rules based on the three-point circumcircle".*)(*Reproduces Tables 1-8,B1,C1 and the 120-function benchmark table.*)(*Requires Wolfram Mathematica\[GreaterEqual]11.3 (tested on 11.3).*)(* ========================================================================\[Equal]*)
ClearAll["Global`*"];
wp=30;
tieTol=10^-25;

(*-------------------------------------------------------------------------*)
(*0. CORE QUADRATURE RULES (30-digit,exact phiCoeffs,Lemma 1 safeguard)*)
(*-------------------------------------------------------------------------*)
phiCoeffs=Table[Binomial[2 (k-1),k-1]/(2^(2 k-3) (2 k+1)),{k,1,14}];

QRPanel[y0_,y1_,y2_,h_,lambda_: 1,safeguard_: False]:=Module[{z0=y0/lambda,z1=y1/lambda,z2=y2/lambda,D,T,l1Sq,l2Sq,cSq,dMin,t,S,theta,R,sigma},D=z0-2 z1+z2;
T=h (z0+z2);
If[D==0,Return[lambda T]];
l1Sq=h^2+(z1-z0)^2;
l2Sq=h^2+(z2-z1)^2;
cSq=4 h^2+(z2-z0)^2;
If[safeguard,dMin=Min[Sign[D] (z0-z1),Sign[D] (z2-z1)];
If[D^2>2 (h^2+dMin^2) (1+10^-25),Return[lambda*(h/3) (z0+4 z1+z2)]]];
t=Min[1,h Abs[D]/Sqrt[l1Sq l2Sq]];
If[t<1/4,S=(cSq/4) Sum[phiCoeffs[[k]] t^(2 k-1),{k,1,14}],theta=2 ArcSin[t];
R=Sqrt[cSq]/(2 t);
S=(1/2) R^2 (theta-Sin[theta])];
sigma=-Sign[D];
lambda (T+sigma S)];

QSPanel[y0_,y1_,y2_,h_,lambda_: 1]:=Module[{z0=y0/lambda,z1=y1/lambda,z2=y2/lambda,D,T,l1Sq,l2Sq,cSq,mu},D=z0-2 z1+z2;
T=h (z0+z2);
If[D==0,Return[lambda T]];
l1Sq=h^2+(z1-z0)^2;
l2Sq=h^2+(z2-z1)^2;
cSq=4 h^2+(z2-z0)^2;
mu=cSq/Sqrt[l1Sq l2Sq];
lambda (T-(h mu D)/6)];

QRComposite[f_,a_,b_,nPanels_,lambda_: 1,safeguard_: False]:=Module[{h=(b-a)/(2 nPanels),ys},ys=f/@SetPrecision[Table[a+i h,{i,0,2 nPanels}],wp];
Sum[QRPanel[ys[[2 k-1]],ys[[2 k]],ys[[2 k+1]],h,lambda,safeguard],{k,1,nPanels}]];

QSComposite[f_,a_,b_,nPanels_,lambda_: 1]:=Module[{h=(b-a)/(2 nPanels),ys},ys=f/@SetPrecision[Table[a+i h,{i,0,2 nPanels}],wp];
Sum[QSPanel[ys[[2 k-1]],ys[[2 k]],ys[[2 k+1]],h,lambda],{k,1,nPanels}]];

QRExtrap[f_,a_,b_,nPanelsFine_,lambda_: 1]:=Module[{nCoarse=nPanelsFine/2},(16 QRComposite[f,a,b,nPanelsFine,lambda]-QRComposite[f,a,b,nCoarse,lambda])/15];

TrapComposite[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,h,ys},h=(b-a)/m;
ys=f/@SetPrecision[Table[a+i h,{i,0,m}],wp];
h (ys[[1]]/2+Total[ys[[2;;-2]]]+ys[[-1]]/2)];

(*Fixed:handles nPanels=1 (m=2) cleanly without Part::partw*)
Simpson13Composite[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,h,ys},h=(b-a)/m;
ys=f/@SetPrecision[Table[a+i h,{i,0,m}],wp];
(h/3) (ys[[1]]+ys[[-1]]+4 Total[ys[[2;;-2;;2]]]+If[m>2,2 Total[ys[[3;;-3;;2]]],0])];

Simpson38Composite[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,h,ys},h=(b-a)/m;
ys=f/@SetPrecision[Table[a+i h,{i,0,m}],wp];
(3 h/8) (ys[[1]]+ys[[-1]]+3 Total[ys[[Select[Range[2,m],Mod[#-1,3]!=0&]]]]+2 Total[ys[[Select[Range[2,m],Mod[#-1,3]==0&]]]])];

BooleComposite[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,h,ys},h=(b-a)/m;
ys=f/@SetPrecision[Table[a+i h,{i,0,m}],wp];
Sum[(2 h/45) (7 ys[[4 k-3]]+32 ys[[4 k-2]]+12 ys[[4 k-1]]+32 ys[[4 k]]+7 ys[[4 k+1]]),{k,1,m/4}]];

WeddleComposite[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,h,ys},h=(b-a)/m;
ys=f/@SetPrecision[Table[a+i h,{i,0,m}],wp];
Sum[(3 h/10) (ys[[6 k-5]]+5 ys[[6 k-4]]+ys[[6 k-3]]+6 ys[[6 k-2]]+ys[[6 k-1]]+5 ys[[6 k]]+ys[[6 k+1]]),{k,1,m/6}]];

(*Verified Gregory rule:exact for polynomials up to degree r*)
GregoryRule[f_,a_,b_,m_,r_]:=Module[{h,ys,base,corr,dfL,dfR,coeffs},h=(b-a)/m;
ys=f/@SetPrecision[Table[a+i h,{i,0,m}],wp];
base=h (ys[[1]]/2+Total[ys[[2;;-2]]]+ys[[-1]]/2);
coeffs={1/12,1/24,19/720,3/160,863/60480};
dfL=Table[Differences[ys[[1;;k+1]],k][[1]],{k,1,r}];
dfR=Table[Differences[ys[[-(k+1);;-1]],k][[1]],{k,1,r}];
corr=h Sum[coeffs[[k]] (dfR[[k]]+(-1)^k dfL[[k]]),{k,1,r}];
base-corr];

CubicSplineNotAKnotComposite[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,h,xs,ys,mat,rhs,c},h=(b-a)/m;
xs=SetPrecision[Table[a+i h,{i,0,m}],wp];
ys=f/@xs;
mat=ConstantArray[0,{m+1,m+1}];
rhs=ConstantArray[0,m+1];
mat[[1,1;;3]]={1,-2,1};
mat[[m+1,m-1;;m+1]]={1,-2,1};
Do[mat[[i,i-1;;i+1]]={h,4 h,h};
rhs[[i]]=3/h (ys[[i+1]]-2 ys[[i]]+ys[[i-1]]),{i,2,m}];
c=LinearSolve[mat,rhs];
Sum[Module[{ci=c[[i]],cip1=c[[i+1]],bi,di},di=(cip1-ci)/(3 h);
bi=(ys[[i+1]]-ys[[i]])/h-h (2 ci+cip1)/3;
ys[[i]] h+bi h^2/2+ci h^3/3+di h^4/4],{i,1,m}]];

GL2Composite[f_,a_,b_,nPanels_]:=Module[{H=(b-a)/nPanels,pt=1/Sqrt[3]},Sum[Module[{mid=a+(k-1/2) H,half=H/2},half (f[mid-half pt]+f[mid+half pt])],{k,1,nPanels}]];

(*Formatting helpers matching manuscript tables*)
sci3[v_]:=If[NumericQ[v],If[v<10^-15,"<=10^-15",ScientificForm[N[v,3],{3,2}]],"N/A"];
sci2[v_]:=If[NumericQ[v],If[v<10^-25,"<1e-25",ScientificForm[N[v,2],2]],"N/A"];
pctFmt[v_]:=Which[!NumericQ[v],"N/A",v<10^-10,"rounding (10^-14)",v<10^-4,ScientificForm[N[v,2],2],v<0.01,NumberForm[N[v,3],{7,5},ExponentFunction->(Null&)],v<0.1,NumberForm[N[v,3],{6,4},ExponentFunction->(Null&)],True,NumberForm[N[v,3],{5,3},ExponentFunction->(Null&)]];
decErr[v_]:=If[v<10^-13,"0",NumberForm[N[v,2],2]];

(*-------------------------------------------------------------------------*)
(*SANITY CHECKS*)
(*-------------------------------------------------------------------------*)
Print["=== SANITY CHECKS ==="];
Print["Not-a-knot spline on x^3 [0,1]: ",N[CubicSplineNotAKnotComposite[#^3&,0,1,12]-1/4,4]];
Print["Gregory(5) on x^5 [0,1]:        ",N[GregoryRule[#^5&,0,1,24,5]-1/6,4]];
Print["QR on quarter circle [0,1]:     ",N[QRComposite[Sqrt[1-#^2]&,0,1,12]-Pi/4,4]];

(*-------------------------------------------------------------------------*)
(*TABLE 1:LOCAL ERROR CONSTANTS FOR e^x AT m=0*)
(*-------------------------------------------------------------------------*)
Print["\n=== TABLE 1: Local error constants for f(x) = e^x at m = 0 ==="];
CRth=-7/180;CSth=1/90;
t1Rows=Join[Table[Module[{ex=Exp[h]-Exp[-h],qr,qs,sR,sS},qr=QRComposite[Exp[#]&,-h,h,1];
qs=QSComposite[Exp[#]&,-h,h,1];
sR=(qr-ex)/h^5;sS=(qs-ex)/h^5;
{NumberForm[N[h],{5,4}],NumberForm[N[sR,9],{12,9}],NumberForm[N[(sR-CRth)/h^2,6],{9,6}],NumberForm[N[sS,9],{12,9}],NumberForm[N[(sS-CSth)/h^2,6],{9,6}]}],{h,{1/10,1/20,1/40,1/80}}],{{"Theory",NumberForm[N[CRth,9],{12,9}],"-",NumberForm[N[CSth,9],{12,9}],"-"}}];
Print[TableForm[t1Rows,TableHeadings->{None,{"h","(QR-I)/h^5","((QR-I)/h^5-CR)/h^2","(QS-I)/h^5","((QS-I)/h^5-CS)/h^2"}}]];

(*-------------------------------------------------------------------------*)
(*TABLE 2:COMPOSITE ERRORS AT N=6& LOG-LOG ORDER OVER 6,12,24,48,96*)
(*-------------------------------------------------------------------------*)
Print["\n=== TABLE 2: Composite errors at N = 6 & observed orders p ==="];
t2Specs={{"e^x on [0,1]",Exp[#]&,0,1},{"sin(x) on [0,Pi]",Sin[#]&,0,Pi},{"1/(1+x) on [0,1]",1/(1+#)&,0,1},{"ln(1+x) on [0,1]",Log[1+#]&,0,1},{"x^4 on [0,1]",#^4&,0,1}};
nsFit={6,12,24,48,96};
fitOrder[errs_]:=-Fit[Transpose[{Log[nsFit],Log[errs]}],{1,t},t][[2,1]];
t2Rows=Table[Module[{nm=t2Specs[[k,1]],f=t2Specs[[k,2]],a=t2Specs[[k,3]],b=t2Specs[[k,4]],ex,eR,eQ,eS},ex=Quiet@NIntegrate[f[t],{t,a,b},WorkingPrecision->wp,PrecisionGoal->25];
eR=Abs[QRComposite[f,a,b,#]-ex]&/@nsFit;
eQ=Abs[QSComposite[f,a,b,#]-ex]&/@nsFit;
eS=Abs[Simpson13Composite[f,a,b,#]-ex]&/@nsFit;
{nm,sci3[eR[[1]]],sci3[eQ[[1]]],sci3[eS[[1]]],NumberForm[N[fitOrder[eR]],{4,2}],NumberForm[N[fitOrder[eQ]],{4,2}],NumberForm[N[fitOrder[eS]],{4,2}]}],{k,1,Length[t2Specs]}];
Print[TableForm[t2Rows,TableHeadings->{None,{"Integrand","QR","QS","Simpson","p(QR)","p(QS)","p(Simp)"}}]];

(*-------------------------------------------------------------------------*)
(*TABLE 3:SINGULAR& INFINITE-DOMAIN INTEGRALS (RELATIVE ERROR %)*)
(*-------------------------------------------------------------------------*)
Print["\n=== TABLE 3: Relative errors (%) for singular & infinite-domain integrals ==="];
t3Tests={{"Vertical tangent","sqrt(1-x^2) [0,1]","none, N=1",Sqrt[1-#^2]&,0,1,1,Pi/4},{"Removable","sin(x)/x [0,Pi]","f(0)=1, N=4",If[#==0,1,Sin[#]/#]&,0,Pi,4,SinIntegral[Pi]},{"x^(-1/2) blow-up","cos(x)/sqrt(x) [0,1]","x=u^2, N=4",2 Cos[#^2]&,0,1,4,Sqrt[2 Pi] FresnelC[Sqrt[2/Pi]]},{"Logarithmic","-ln(x) [0,1]","x=u^3, N=8",If[#==0,0,-9 #^2 Log[#]]&,0,1,8,1},{"Semi-infinite","e^(-x^2) [0,inf)","x=t/(1-t), N=16",If[#==1,0,Exp[-(#/(1-#))^2]/(1-#)^2]&,0,1,16,Sqrt[Pi]/2},{"Semi-infinite","1/(1+x^4) [0,inf)","x=t/(1-t), N=16",If[#==1,0,1/((1+(#/(1-#))^4)*(1-#)^2)]&,0,1,16,Pi/(2 Sqrt[2])},{"Doubly infinite","e^(-x^2)cos(x) (-inf,inf)","x=t/(1-t^2), N=16",If[Abs[#]==1,0,Exp[-(#/(1-#^2))^2]*Cos[#/(1-#^2)]*(1+#^2)/(1-#^2)^2]&,-1,1,16,Sqrt[Pi] Exp[-1/4]}};
t3Rows=Table[Module[{reg=t3Tests[[k,1]],nm=t3Tests[[k,2]],tr=t3Tests[[k,3]],f=t3Tests[[k,4]],a=t3Tests[[k,5]],b=t3Tests[[k,6]],n=t3Tests[[k,7]],ex=t3Tests[[k,8]]},{reg,nm,tr,pctFmt[100 Abs[ex-QRComposite[f,a,b,n]]/Abs[ex]],pctFmt[100 Abs[ex-QSComposite[f,a,b,n]]/Abs[ex]],pctFmt[100 Abs[ex-Simpson13Composite[f,a,b,n]]/Abs[ex]]}],{k,1,Length[t3Tests]}];
Print[TableForm[t3Rows,TableHeadings->{None,{"Regime","Test integral","Treatment, N","QR","QS","Simpson"}}]];

(*-------------------------------------------------------------------------*)
(*FULL 120-FUNCTION BENCHMARK LIST*)
(*-------------------------------------------------------------------------*)
functionsList={{"1. Pure Circular Arc",Sqrt[1-x^2],0,1},{"2. Inverted Sagitta Arc",5-Sqrt[25-x^2],0,4},{"3. Scaled Elliptic Arc",Sqrt[4-2*x^2],0,1},{"4. Tilted Circular Arc",Sqrt[4-x^2]+x,0,3/2},{"5. Hyperbolic Conic Arc",Sqrt[1+(1/2)*x^2],0,2},{"6. Off-Center Circular Arc",Sqrt[9-(x-1)^2],-1,3},{"7. Surveying Pipe Section",10-Sqrt[100-x^2],-6,6},{"8. Power Radical",(1-x^2)^(3/5),0,95/100},{"9. Asymmetric Radical",Sqrt[x*(1-x)],1/10,9/10},{"10. Square Root Slope",Sqrt[x],1/100,1},{"11. Square Root Slope (x >= 1)",Sqrt[x],1,5},{"12. Cube Root x^(1/3)",x^(1/3),0,1},{"13. Cusp Power x^(2/3)",x^(2/3),0,1},{"14. Fractional Power x^(2/5)",x^(2/5),0,1},{"15. Relativistic Lorentz",1/Sqrt[1-x^2],0,95/100},{"16. Elliptic Bar Torsion",x/Sqrt[1-(1/2)*x^4],0,95/100},{"17. Chandrasekhar Mass",x^2/Sqrt[1+x^2],0,3},{"18. Cissoid of Diocles Kernel",Sqrt[x^3/(2-x)],0,9/5},{"19. Astroid Pedal Curve",(1-x^(2/3))^(3/2),0,1},{"20. Tractrix Generating Kernel",Sqrt[1-x^2]/x,1/5,1},{"21. Cycloid Arch Height",Sqrt[2*x-x^2],0,2},{"22. Lemniscate Arc Kernel",1/Sqrt[1-x^4],0,9/10},{"23. Polynomial Degree 2",x^2,0,2},{"24. Reciprocal 1/x^2 (Unit Scale)",1/x^2,1,5},{"25. Reciprocal 100/x^2 (Scaled)",100/x^2,1,5},{"26. Poly x^2 + 1",x^2+1,0,2},{"27. Reciprocal 1/(x^2 + 1)",1/(x^2+1),0,2},{"28. Polynomial Degree 3",x^3,0,2},{"29. Reciprocal 1/x^3",1/x^3,1,3},{"30. Poly x^3 + 1",x^3+1,0,2},{"31. Reciprocal 1/(x^3 + 1)",1/(x^3+1),0,2},{"32. Polynomial Degree 4",x^4,0,2},{"33. Inflection Polynomial",x^3-3*x,0,2},{"34. Legendre Polynomial P4(x)",(35*x^4-30*x^2+3)/8,0,1/2},{"35. Chebyshev Polynomial T4(x)",8*x^4-8*x^2+1,0,1/2},{"36. Arctan Kernel [0, 2]",1/(1+x^2),0,2},{"37. Simple Reciprocal 1/x",1/x,1,5},{"38. Shifted Reciprocal 1/(1 + x)",1/(1+x),0,4},{"39. Runge Phenomenon",1/(1+25*x^2),-1,1},{"40. Biot-Savart Kernel",1/(1+x^2)^(3/2),0,4},{"41. Cauchy Density",1/(Pi*(1+x^2)),-3,3},{"42. Student-t Density (v=3)",(1+x^2/3)^(-2),-2,2},{"43. Witch of Agnesi",8/(x^2+4),-2,2},{"44. Serpentine Curve",4*x/(x^2+4),0,3},{"45. Lennard-Jones Repulsion",1/x^6-2/x^3,1,5/2},{"46. Gaussian Integral",Exp[-x^2],0,1},{"47. Standard Exponential [0, 1]",Exp[x],0,1},{"48. Exp(x) [-5, 0] (Decaying)",Exp[x],-5,0},{"49. Exp(x) [-1, 1] (Cross-Zero)",Exp[x],-1,1},{"50. Exp(-x) [0, 5] (Decaying)",Exp[-x],0,5},{"51. Exp(-x) [-5, 0] (Growing)",Exp[-x],-5,0},{"52. Exp(-x) [-1, 1] (Cross-Zero)",Exp[-x],-1,1},{"53. Exp(1/x) [1, 2] (Well-Scaled)",Exp[1/x],1,2},{"54. Exp(1/x) [0.5, 2] (Steep)",Exp[1/x],1/2,2},{"55. Rapid Exponential",Exp[3*x],0,1},{"56. Quantum Oscillator",(4*x^2-2)*Exp[-x^2/2],-2,2},{"57. Radial Gamma Density",x^4*Exp[-x],0,8},{"58. Log-Normal Density",(1/x)*Exp[-Log[x]^2/2],1/10,3},{"59. Dawson Integral Kernel",Exp[x^2-4],0,2},{"60. Exponential Integral Kernel",Exp[-x]/x,1/2,3},{"61. Beta Distribution Kernel",x^(3/2)*(1-x)^(5/2),0,1},{"62. Weibull Reliability Kernel",3*x^2*Exp[-x^3],0,2},{"63. Maxwell-Boltzmann Speed",x^2*Exp[-x^2],0,5/2},{"64. Rayleigh Distribution",x*Exp[-x^2/2],0,3},{"65. Hermite-Gauss Wavefunction",(2*x^2-1)*Exp[-x^2/2],0,2},{"66. Log-Integral li(x)",1/Log[x],2,10},{"67. Natural Logarithm [1, 3]",Log[x],1,3},{"68. Natural Log [0.1, 2] (Near 0)",Log[x],1/10,2},{"69. Dilogarithm Kernel",Log[x]/(1-x),1/100,99/100},{"70. Shifted Logarithm [0, 1]",Log[1+x],0,1},{"71. Quadratic Log Kernel",Log[1+x^2],0,2},{"72. Shannon Entropy Kernel",-x*Log[x],1/100,1},{"73. Sinc Function",Sin[x]/x,1/1000,Pi},{"74. Fresnel Cosine",Cos[x^2],0,Sqrt[2*Pi]},{"75. Arctan Substitution",Sin[x]/(1+Cos[x]^2),0,Pi/2},{"76. Chirp Wavelet",Exp[-x^2]*Cos[5*x^2],0,2},{"77. Fresnel Sine",Sin[x^2],0,2},{"78. Cosine Integral Kernel",(1-Cos[x])/x,1/100,Pi},{"79. Damped Harmonic Wave",Exp[-(1/2)*x]*Cos[x],0,3/2},{"80. Hyperbolic Sine",Sinh[x],0,2},{"81. Gudermannian",2*ArcTan[Exp[x]]-Pi/2,0,3},{"82. Catenary Arch",Cosh[x],-1,1},{"83. Hyperbolic Tangent",Tanh[x],0,2},{"84. Hyperbolic Secant",Sech[x],-2,2},{"85. Soliton KdV Wave",Sech[x]^2,-2,2},{"86. Inverse Sine",ArcSin[x],0,95/100},{"87. Inverse Tangent",ArcTan[x],0,2},{"88. Inverse Cosine",ArcCos[x],0,95/100},{"89. Inverse Hyperbolic Sine",ArcSinh[x],0,3},{"90. Inverse Hyperbolic Cosine",ArcCosh[x],105/100,4},{"91. Inverse Hyperbolic Tangent",ArcTanh[x],0,9/10},{"92. Planck Radiation",x^3/(Exp[x]-1),1/1000,5},{"93. Debye Heat Kernel",x^4/(Exp[x]-1),1/100,6},{"94. Fermi-Dirac Step",1/(Exp[10*(x-2)]+1),0,4},{"95. Fermi-Dirac 1/2",Sqrt[x]/(Exp[x-1]+1),1/100,4},{"96. Fermi-Dirac 3/2",x^(3/2)/(Exp[x-2]+1),1/100,6},{"97. Bose-Einstein Condensate",Sqrt[x]/(Exp[x]-1),1/20,4},{"98. GELU Activation",(x/2)*(1+Erf[x/Sqrt[2]]),-3,3},{"99. Logistic Sigmoid",1/(1+Exp[-x]),-3,3},{"100. Swish Activation",x/(1+Exp[-x]),-2,2},{"101. Softplus Activation",Log[1+Exp[x]],-2,2},{"102. Mish Activation",x*Tanh[Log[1+Exp[x]]],-2,2},{"103. Elliptic K(k)",1/Sqrt[1-(4/5)*Sin[x]^2],0,Pi/2},{"104. Elliptic E(k)",Sqrt[1-(9/10)*Sin[x]^2],0,Pi/2},{"105. Elliptic Integral Pi(n,k)",1/((1-(1/2)*Sin[x]^2)*Sqrt[1-(4/5)*Sin[x]^2]),0,Pi/2},{"106. Bessel J0(x)",BesselJ[0,x],0,5},{"107. Bessel J1(x)",BesselJ[1,x],0,4},{"108. Airy Disc Optics",(2*BesselJ[1,x]/x)^2,1/1000,8},{"109. Bessel J2(x)",BesselJ[2,x],0,5},{"110. Modified Bessel I0(x)",BesselI[0,x],0,2},{"111. Modified Bessel K0(x)",BesselK[0,x],1/2,3},{"112. Spherical Bessel j1(x)",Sin[x]/x^2-Cos[x]/x,1/100,4},{"113. Airy Function",AiryAi[x],0,5},{"114. Airy Bi Function",AiryBi[x],0,2},{"115. Log-Gamma",LogGamma[x],1,5},{"116. Euler Gamma Function",Gamma[x],1,4},{"117. Digamma Function",PolyGamma[x],1,4},{"118. Trigamma Function",PolyGamma[1,x],1,4},{"119. Complementary Error",Erfc[x],0,2},{"120. Error Function",Erf[x],0,2}};

(*Evaluate all 120 functions at N=12 panels (25 nodes)*)
nP=12;m=2 nP;
runOne[entry_]:=Module[{name,expr,a,b,f,exact,eT,eS13,eS38,eQR,eQRsafe,eQS,eQRs,eB,eW,eG3,eG5,eSp,eGL2},{name,expr,a,b}=entry;
f=(expr/.x->#)&;
exact=Quiet@NIntegrate[f[t],{t,a,b},WorkingPrecision->wp,PrecisionGoal->25,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
eT=Abs[exact-Quiet@TrapComposite[f,a,b,nP]];
eS13=Abs[exact-Quiet@Simpson13Composite[f,a,b,nP]];
eS38=Abs[exact-Quiet@Simpson38Composite[f,a,b,nP]];
eQR=Abs[exact-Quiet@QRComposite[f,a,b,nP,1,False]];
eQRsafe=Abs[exact-Quiet@QRComposite[f,a,b,nP,1,True]];
eQS=Abs[exact-Quiet@QSComposite[f,a,b,nP]];
eQRs=Abs[exact-Quiet@QRExtrap[f,a,b,nP]];
eB=Abs[exact-Quiet@BooleComposite[f,a,b,nP]];
eW=Abs[exact-Quiet@WeddleComposite[f,a,b,nP]];
eG3=Abs[exact-Quiet@GregoryRule[f,a,b,m,2]];
eG5=Abs[exact-Quiet@GregoryRule[f,a,b,m,5]];
eSp=Abs[exact-Quiet@CubicSplineNotAKnotComposite[f,a,b,nP]];
eGL2=Abs[exact-Quiet@GL2Composite[f,a,b,nP]];
<|"name"->name,"exact"->exact,"Trap"->eT,"Simp13"->eS13,"Simp38"->eS38,"QR"->eQR,"QR_safe"->eQRsafe,"QS"->eQS,"QR*"->eQRs,"Boole"->eB,"Weddle"->eW,"Greg3"->eG3,"Greg5"->eG5,"Spline"->eSp,"GL2"->eGL2|>];

masterErr=runOne/@functionsList;
countWins[data_,a_,b_]:=Count[data,r_/;NumericQ[r[a]]&&NumericQ[r[b]]&&r[b]>tieTol&&r[a]<r[b]];
medErr[data_,key_]:=N[Median[Select[data[[All,key]],NumericQ]],3];

(* ===TABLE 4:Manuscript Format (N=12 panels,25 nodes,lambda=1)===*)Print["\n=== TABLE 4: Equal-cost comparison on 120 integrands by class (N = 12, 25 nodes, lambda = 1) ==="];

errTrap=masterErr[[All,"Trap"]];
errSimp13=masterErr[[All,"Simp13"]];
errSimp38=masterErr[[All,"Simp38"]];
errGreg3=masterErr[[All,"Greg3"]];
errSpline=masterErr[[All,"Spline"]];
errQR=masterErr[[All,"QR"]];
errQS=masterErr[[All,"QS"]];
errGL2=masterErr[[All,"GL2"]];

classArcs=Union[Range[1,7],{9,21}];
classRadical=Union[Complement[Range[8,22],{9,21}],{24,25,27,29,31},Range[86,91]];
classSteep={8,10,12,13,14,15,16,18,19,20,86,95,96};
classPoly={23,26,28,30,32,33,34,35};
classLog={37,38,57,58,60,66,67,68,69,70,71,72,115,116,117,118};
classOsc={39,73,74,75,76,77,78,79,106,107,108,109,112,113};
allIdx=Range[1,120];
classSmooth=Complement[allIdx,Union[classArcs,classRadical,classPoly,classLog,classOsc]];

classOrder={{"Circular and conic arcs",classArcs},{"Radical / inverse-function / algebraic",classRadical},{"steep-endpoint subset*",classSteep},{"Logarithmic and gamma-type",classLog},{"Smooth analytic",classSmooth},{"Polynomials",classPoly},{"Oscillatory or sharply peaked",classOsc},{"All",allIdx}};

medianRatio[errsNum_,errsDen_,idxs_]:=Module[{vals},vals=Select[Table[If[errsDen[[i]]>tieTol,N[errsNum[[i]]/errsDen[[i]],10],Nothing],{i,idxs}],NumericQ];
If[Length[vals]==0,"\[Infinity]",With[{m=Median[vals]},If[m<10^-15,"\[TildeTilde] 0 (rounding)",NumberForm[N[m],{6,2}]]]]];

table4Row[{cname_,idxs_}]:=Module[{n,qrS,qsS,qrG,best,mQR,mQS},n=Length[idxs];
qrS=Count[idxs,i_/;errSimp13[[i]]>tieTol&&errQR[[i]]<errSimp13[[i]]];
qsS=Count[idxs,i_/;errSimp13[[i]]>tieTol&&errQS[[i]]<errSimp13[[i]]];
qrG=Count[idxs,i_/;errGL2[[i]]>tieTol&&errQR[[i]]<errGL2[[i]]];
best=Count[idxs,i_/;With[{mComp=Min[errTrap[[i]],errSimp13[[i]],errSimp38[[i]],errGreg3[[i]],errSpline[[i]]]},mComp>tieTol&&Min[errQR[[i]],errQS[[i]]]<mComp]];
mQR=medianRatio[errQR,errSimp13,idxs];
mQS=medianRatio[errQS,errSimp13,idxs];
{cname,n,qrS,qsS,qrG,best,mQR,mQS}];

table4Data=table4Row/@classOrder;

Print[TableForm[table4Data,TableHeadings->{None,{"Class","No.","QR < Simp.","QS < Simp.","QR < GL2","QR or QS best of all","Median E(QR)/E(Simp.)","Median E(QS)/E(Simp.)"}},TableAlignments->{Left,Center},TableSpacing->{1,2}]];
(*-------------------------------------------------------------------------*)
(*TABLE 5:15 SELECTED INTEGRANDS (N=12,25 nodes)*)
(*-------------------------------------------------------------------------*)
Print["\n=== TABLE 5: Absolute errors at equal cost (N = 12, 25 nodes) ==="];
idx5={1,7,5,83,10,19,23,36,47,67,73,75,88,103,106};
Print[TableForm[Table[Module[{r=masterErr[[i]]},{i,r["name"],sci3[r["QR"]],sci3[r["QS"]],sci3[r["Simp13"]],sci3[r["Greg3"]]}],{i,idx5}],TableHeadings->{None,{"#","Integrand","QR Exact","QS Simplified","Simpson 1/3","Gregory (3)"}}]];

(*-------------------------------------------------------------------------*)
(*TABLE 6:CIRCULAR& ELLIPTIC ARCH CROSS-SECTION AREA ERRORS (m^2)*)
(*-------------------------------------------------------------------------*)
Print["\n=== TABLE 6: Cross-section area errors (m^2) ==="];
circArch=(4+Sqrt[(13/2)^2-#^2]-Sqrt[(13/2)^2-25])&;
ellArch=(4 Sqrt[1-#^2/25])&;
cEx=Quiet@NIntegrate[circArch[t],{t,-5,5},WorkingPrecision->wp,PrecisionGoal->25];
eEx=10 Pi;
Print[TableForm[Join[Table[{"Circular arch",n,decErr[Abs[cEx-QRComposite[circArch,-5,5,n]]],decErr[Abs[cEx-QSComposite[circArch,-5,5,n]]],decErr[Abs[cEx-Simpson13Composite[circArch,-5,5,n]]]},{n,{4,8,12}}],Table[{"Elliptic arch",n,decErr[Abs[eEx-QRComposite[ellArch,-5,5,n]]],decErr[Abs[eEx-QSComposite[ellArch,-5,5,n]]],decErr[Abs[eEx-Simpson13Composite[ellArch,-5,5,n]]]},{n,{4,8,12}}]],TableHeadings->{None,{"Profile","N","QR","QS","Simpson"}}]];

(*-------------------------------------------------------------------------*)(*TABLE 7:EXACT MATCH TO MANUSCRIPT (a) and (b)*)(*-------------------------------------------------------------------------*)Print["\n=== TABLE 7(a): Relative error of QR for e^x on [0,1] (N = 12) ==="];
lambdaAuto[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,h,ys,rng},h=(b-a)/m;
ys=f/@SetPrecision[Table[a+i h,{i,0,m}],wp];
rng=Max[ys]-Min[ys];
If[rng==0,1,rng/(b-a)]];

fExp=Exp[#]&;
exExp=Exp[1]-1;
eSimpExp=Abs[exExp-Simpson13Composite[fExp,0,1,12]]/exExp;
t7aRows=Table[Module[{la,e1,eAuto},la=lambdaAuto[alpha fExp[#]&,0,1,12];
e1=Abs[exExp-(1/alpha) QRComposite[alpha fExp[#]&,0,1,12,1]]/exExp;
eAuto=Abs[exExp-(1/alpha) QRComposite[alpha fExp[#]&,0,1,12,la]]/exExp;
{alpha,sci2[e1],sci2[eAuto],sci2[eSimpExp]}],{alpha,{1/100,1/10,1,10,100}}];
Print[TableForm[t7aRows,TableHeadings->{None,{"alpha","QR, lambda=1","QR, lambda_auto","Simpson"}}]];

Print["\n=== TABLE 7(b): Wins over Simpson by class (f -> alpha*f, lambda=1, and lambda_auto) ==="];
alphas={1/100,1/10,1,10,100};
t7bData=Table[Module[{f=(entry[[2]]/.x->#)&,a=entry[[3]],b=entry[[4]],ex,eS,eAlphas,la,eAuto},ex=Quiet@NIntegrate[f[t],{t,a,b},WorkingPrecision->wp,PrecisionGoal->25];
eS=Abs[ex-Quiet@Simpson13Composite[f,a,b,12]];
eAlphas=Table[Abs[ex-Quiet@((1/al) QRComposite[al f[#]&,a,b,12,1])],{al,alphas}];
la=lambdaAuto[f,a,b,12];
eAuto=Abs[ex-Quiet@QRComposite[f,a,b,12,la]];
<|"eS"->eS,"a001"->eAlphas[[1]],"a01"->eAlphas[[2]],"a1"->eAlphas[[3]],"a10"->eAlphas[[4]],"a100"->eAlphas[[5]],"auto"->eAuto|>],{entry,functionsList}];
idxArc=Union[Range[1,7],{9,21}];
idxRad=Join[Complement[Range[8,22],{9,21}],{24,25,27,29,31},Range[86,91]];
idxSteep={8,10,12,13,14,15,16,18,19,20,86,95,96};
idxPoly={23,26,28,30,32,33,34,35};
idxLog=Join[{37,38,57,58,60},Range[66,72],Range[115,118]];
idxOsc=Join[{39},Range[73,79],Range[106,109],{112,113}];
idxSmooth=Complement[Range[1,120],Union[idxArc,idxRad,idxPoly,idxLog,idxOsc]];

b1Classes={{"Circular and conic arcs",idxArc},{"Radical / inverse-function / algebraic",idxRad},{" steep-endpoint subset*",idxSteep},{"Logarithmic and gamma-type",idxLog},{"Smooth analytic",idxSmooth},{"Polynomials",idxPoly},{"Oscillatory or sharply peaked",idxOsc},{"All",Range[1,120]}};
t7bRows=Table[Module[{sub=t7bData[[c[[2]]]]},{c[[1]],Length[c[[2]]],Count[sub,r_/;r["eS"]>tieTol&&r["a001"]<r["eS"]],Count[sub,r_/;r["eS"]>tieTol&&r["a01"]<r["eS"]],Count[sub,r_/;r["eS"]>tieTol&&r["a1"]<r["eS"]],Count[sub,r_/;r["eS"]>tieTol&&r["a10"]<r["eS"]],Count[sub,r_/;r["eS"]>tieTol&&r["a100"]<r["eS"]],Count[sub,r_/;r["eS"]>tieTol&&r["auto"]<r["eS"]]}],{c,b1Classes}];
Print[TableForm[t7bRows,TableHeadings->{None,{"Class","No.","alpha=0.01","alpha=0.1","alpha=1","alpha=10","alpha=100","lambda_auto"}}]];

(*-------------------------------------------------------------------------*)
(*TABLE 8:SQUARE-ROOT ENDPOINT INTEGRAL sqrt(x) ON[0,1]*)
(*-------------------------------------------------------------------------*)
Print["\n=== TABLE 8: Square-root endpoint sqrt(x) on [0,1] ==="];
ns8={4,8,16,32,64,128,256,512};
e8R=Abs[QRComposite[Sqrt[#]&,0,1,#]-2/3]&/@ns8;
e8Q=Abs[QSComposite[Sqrt[#]&,0,1,#]-2/3]&/@ns8;
e8S=Abs[Simpson13Composite[Sqrt[#]&,0,1,#]-2/3]&/@ns8;
Print[TableForm[Table[{ns8[[k]],If[k==1,sci3[e8R[[k]]],Row[{sci3[e8R[[k]]]," (",NumberForm[N[Log[2,e8R[[k-1]]/e8R[[k]]]],{4,2}],")"}]],If[k==1,sci3[e8Q[[k]]],Row[{sci3[e8Q[[k]]]," (",NumberForm[N[Log[2,e8Q[[k-1]]/e8Q[[k]]]],{4,2}],")"}]],If[k==1,sci3[e8S[[k]]],Row[{sci3[e8S[[k]]]," (",NumberForm[N[Log[2,e8S[[k-1]]/e8S[[k]]]],{4,2}],")"}]]},{k,1,Length[ns8]}],TableHeadings->{None,{"N","QR","QS","Simpson"}}]];

(*---Class index definitions matching Section 6.1---*)
idxArc=Union[Range[1,7],{9,21}];
idxRad=Join[Complement[Range[8,22],{9,21}],{24,25,27,29,31},Range[86,91]];
idxSteep={8,10,12,13,14,15,16,18,19,20,86,95,96};
idxPoly={23,26,28,30,32,33,34,35};
idxLog=Join[{37,38,57,58,60},Range[66,72],Range[115,118]];
idxOsc=Join[{39},Range[73,79],Range[106,109],{112,113}];
idxSmooth=Complement[Range[1,120],Union[idxArc,idxRad,idxPoly,idxLog,idxOsc]];

b1Classes={{"Circular and conic arcs",idxArc},{"Radical / inverse-function / algebraic",idxRad},{" steep-endpoint subset*",idxSteep},{"Logarithmic and gamma-type",idxLog},{"Smooth analytic",idxSmooth},{"Polynomials",idxPoly},{"Oscillatory or sharply peaked",idxOsc},{"All",Range[1,120]}};

(*-------------------------------------------------------------------------*)
(*TABLE B1:EXACT CLASS BREAKDOWN (QR*at N=12,25 nodes)*)
(*-------------------------------------------------------------------------*)
Print["\n=== TABLE B1: Extrapolated rule QR* (N = 12, 25 nodes) ==="];
Print[TableForm[Table[Module[{sub=masterErr[[c[[2]]]]},{c[[1]],Length[c[[2]]],countWins[sub,"QR*","Simp13"],countWins[sub,"QR*","Boole"],countWins[sub,"QR*","Weddle"]}],{c,b1Classes}],TableHeadings->{None,{"Class","No.","vs Simpson","vs Boole","vs Weddle"}}]];

(*-------------------------------------------------------------------------*)
(*TABLE C1:EQUAL-NODE COMPARISON AT 17,25,33 NODES (N=8,12,16)*)
(*-------------------------------------------------------------------------*)
RombergComposite[f_,a_,b_,nPanels_]:=Module[{m=2 nPanels,kMax,R},kMax=Round[Log[2,m]]+1;
R=Table[0,{kMax},{kMax}];
R[[All,1]]=Table[TrapComposite[f,a,b,2^(j-2)],{j,1,kMax}];
(*Use exact m=2^p Trapezoid*)R[[1,1]]=(b-a)/2 (f[SetPrecision[a,wp]]+f[SetPrecision[b,wp]]);
Do[Module[{nSub=2^(j-1),h},h=(b-a)/nSub;
R[[j,1]]=h (f[SetPrecision[a,wp]]/2+Total[f/@SetPrecision[Table[a+i h,{i,1,nSub-1}],wp]]+f[SetPrecision[b,wp]]/2)],{j,2,kMax}];
Do[R[[j,k]]=(4^(k-1) R[[j,k-1]]-R[[j-1,k-1]])/(4^(k-1)-1),{k,2,kMax},{j,k,kMax}];
R[[kMax,kMax]]];

evalAtN[entry_,nPanels_]:=Module[{name,expr,a,b,f,exact,m=2 nPanels},{name,expr,a,b}=entry;
f=(expr/.x->#)&;
exact=Quiet@NIntegrate[f[t],{t,a,b},WorkingPrecision->wp,PrecisionGoal->25,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
<|"QR"->Abs[exact-Quiet@QRComposite[f,a,b,nPanels]],"QR*"->Abs[exact-Quiet@QRExtrap[f,a,b,nPanels]],"Simp13"->Abs[exact-Quiet@Simpson13Composite[f,a,b,nPanels]],"Boole"->Abs[exact-Quiet@BooleComposite[f,a,b,nPanels]],"Weddle"->If[Mod[m,6]==0,Abs[exact-Quiet@WeddleComposite[f,a,b,nPanels]],Missing[]],"Greg3"->Abs[exact-Quiet@GregoryRule[f,a,b,m,2]],"Greg5"->Abs[exact-Quiet@GregoryRule[f,a,b,m,5]],"Spline"->Abs[exact-Quiet@CubicSplineNotAKnotComposite[f,a,b,nPanels]],"Romb"->If[IntegerQ[Log[2,m]],Abs[exact-Quiet@RombergComposite[f,a,b,nPanels]],Missing[]]|>];

Print["\n=== TABLE C1: Equal-node comparison (17, 25, 33 nodes) ==="];
c1Data=Table[n->(evalAtN[#,n]&/@functionsList),{n,{8,12,16}}]//Association;
c1Rows=Flatten[Table[Module[{d=c1Data[n],nodes=2 n+1,hasW=Mod[2 n,6]==0,hasR=IntegerQ[Log[2,2 n]]},{rule,nodes,countWins[d,rule,"Simp13"],countWins[d,rule,"Boole"],If[hasW,countWins[d,rule,"Weddle"],"-"],countWins[d,rule,"Greg3"],countWins[d,rule,"Greg5"],countWins[d,rule,"Spline"],If[hasR,countWins[d,rule,"Romb"],"-"]}],{rule,{"QR","QR*"}},{n,{8,12,16}}],1];
Print[TableForm[c1Rows,TableHeadings->{None,{"Rule","Nodes","Simpson","Boole","Weddle","Gregory (3)","Gregory (5)","Spline","Romberg"}}]];
(*-------------------------------------------------------------------------*)
(*FULL 120-FUNCTION BENCHMARK TABLE*)
(*-------------------------------------------------------------------------*)
Print["\n=== FULL 120-FUNCTION BENCHMARK TABLE (N = 12, 25 nodes) ==="];
fullRows=Table[Module[{r=masterErr[[i]]},{r["name"],N[r["exact"],7],sci2[r["Trap"]],sci2[r["Simp13"]],sci2[r["Simp38"]],sci2[r["QR"]],sci2[r["QS"]],sci2[r["QR*"]],sci2[r["Boole"]],sci2[r["Weddle"]],sci2[r["Greg3"]],sci2[r["Greg5"]],sci2[r["Spline"]],sci2[r["GL2"]]}],{i,1,Length[masterErr]}];

Print[TableForm[fullRows,TableHeadings->{None,{"Function","Exact","Trap","Simp13","Simp38","QR","QS","QR*","Boole","Weddle","Greg3","Greg5","Spline","GL2"}}]];







