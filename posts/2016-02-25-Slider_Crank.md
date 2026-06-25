---
layout:     post
title:        3D Slider-crank 
author:     Mellean
tags: 	matlab  dynamic template
subtitle:   A toy system
category:  ToyDIM
visualworkflow: true
---
{% if page.visualworkflow == true %}
   {% include workflowmatlab.html %}
{% endif %}   
   

<!--
This HTML was auto-generated from MATLAB code.
To make changes, update the MATLAB code and republish this document.
-->
<pre class="codeinput">
<span class="comment">%------------------------------Multibody Dynamic--------------------------%</span>
<span class="comment">%------------------------------A toy system-------------------------------%</span>
<span class="comment">% Problem:  3D slider-crank</span>

<img src="images/slider_crank_01.png" alt=""> 

<span class="comment">% Author: Mellean</span>
<span class="comment">% Data: 25Fev16</span>
<span class="comment">% Version: 1.1</span>
<span class="comment">%-------------------------------------------------------------------------%</span>
clc
clear <span class="string">all</span>
<span class="comment">%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%</span>
<span class="comment">% Glabal variables used to</span>
<span class="comment">%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%</span>

addpath(<span class="string">'../dynamic'</span>)

<span class="keyword">global</span> World <span class="comment">% used to describe the world</span>
<span class="keyword">global</span> BodyList <span class="comment">% List with body identifiers</span>
<span class="keyword">global</span> JointList <span class="comment">% List with dynamic constrains identifiers</span>
<span class="keyword">global</span> Bodies <span class="comment">% Structure with every rigid bodies in the system</span>
<span class="keyword">global</span> Joints <span class="comment">% Structure with dynamics constrains</span>
<span class="keyword">global</span> Simulation
<span class="keyword">global</span> Motors
<span class="keyword">global</span> Motor


<span class="keyword">global</span> TT Err Ke Pe
</pre>

<h2>World parameters <a name="1"></a></h2>

<pre class="codeinput">World.gravity=[0;0;0]; <span class="comment">% force to be applied on each body</span>

World.ElasticNet = false;  <span class="comment">% force are generated using and elastic network</span>
World.Regularistion = true;
World.RFactor = 1e-15;     <span class="comment">% regularization factor</span>
World.FMNcontact = false;
World.FMNdensity = false;

<span class="comment">% Contact</span>
World.n=1.5;
World.e=0.6;
World.k=2*10^4;
World.mu=0.74;

<span class="comment">% Baumgarte Method</span>
World.alpha=5.0;
World.beta=5.0;

<span class="comment">% Debugging information</span>

World.C1=[];
World.Err=[];

<span class="comment">% Flexible Multibody system</span>
World.Flexible=false;
</pre>

<h2>Multibody system configuration <a name="2"></a></h2>

<pre class="codeinput">
BodyList={<span class="string">'Ground'</span>,<span class="string">'C1'</span>,<span class="string">'C2'</span>,<span class="string">'C3'</span>}; <span class="comment">% list of system bodies</span>
JointList={<span class="string">'Fix'</span>,<span class="string">'J1'</span>,<span class="string">'J2'</span>,<span class="string">'J3'</span>,<span class="string">'Slide'</span>}; <span class="comment">% list of dynamic constrains</span>
Motors={'Chank'};

<span class="comment">%Ground: body C1</span>
<span class="comment">%Geometry</span>

Bodies.Ground.geo.m=1; <span class="comment">% mass</span>
Bodies.Ground.flexible=false;

<span class="comment">% Inertia tensor for body Ground</span>
Bodies.Ground.geo.JP=diag([1,1,1]);

<span class="comment">% Points in body C1</span>
Bodies.Ground.PointsList={<span class="string">'P1'</span>,<span class="string">'A'</span>};
Bodies.Ground.Points.P1.sPp=[0,0.5,0]'; <span class="comment">% local frame coordinates</span>
Bodies.Ground.Points.A.sPp=[0,5,0]';  <span class="comment">% B is a reference point used on the slicer</span>

<span class="comment">% Vectors in body C1</span>
Bodies.Ground.VectorsList={<span class="string">'V0'</span>,<span class="string">'V1'</span>,<span class="string">'V2'</span>};
Bodies.Ground.Vectors.V0.sP=[1,0,0]'; <span class="comment">% local frame coordinates</span>
Bodies.Ground.Vectors.V1.sP=[0,1,0]';
Bodies.Ground.Vectors.V2.sP=[0,0,1]';

<span class="comment">% Body initial values</span>
Bodies.Ground.r=[0,0.0,0]'; <span class="comment">% Body initial position in global coordinates</span>
Bodies.Ground.r_d=[0,0,0]';  <span class="comment">% initial velocity</span>
Bodies.Ground.r_dd=[0,0,0]';  <span class="comment">% initial acceleration</span>
Bodies.Ground.p=[1,0,0,0]';  <span class="comment">% initial Euler parameters</span>
Bodies.Ground.p_d=[0,0,0,0]';<span class="comment">% Euler parameters derivative</span>
Bodies.Ground.w=[0,0,0]';    <span class="comment">% initial angular velocity</span>
Bodies.Ground.wp=[0,0,0]';  <span class="comment">% initial angular acceleration</span>
Bodies.Ground.np=[0,0,0]';   <span class="comment">% initial moment</span>
Bodies.Ground.exists=true;

<span class="comment">%Body C1 a Rod</span>
<span class="comment">%%Geometry</span>
Bodies.C1.geo.m=1; <span class="comment">% rod mass</span>
Bodies.C1.geo.h=1; <span class="comment">% rod length</span>
Bodies.C1.geo.r=1; <span class="comment">% rod radius</span>
Bodies.C1.flexible=false;

<span class="comment">% Inertia tensor for body C1</span>
Bodies.C1.geo.JP=diag([1/12*(Bodies.C1.geo.m*(3*Bodies.C1.geo.r^2+Bodies.C1.geo.h^2)),1/2*(Bodies.C1.geo.m*Bodies.C1.geo.r^2),<span class="keyword">...</span>
     1/12*(Bodies.C1.geo.m*(3*Bodies.C1.geo.r^2+Bodies.C1.geo.h^2))]);

<span class="comment">%List of points in body C1</span>
Bodies.C1.PointsList={<span class="string">'P1'</span>,<span class="string">'P2'</span>};

Bodies.C1.Points.P1.sPp=[0,-0.5,0]';
Bodies.C1.Points.P2.sPp=[0,0.5,0]';

<span class="comment">%List of vectors in body C1</span>
Bodies.C1.VectorsList={<span class="string">'V0'</span>,<span class="string">'V1'</span>,<span class="string">'V2'</span>};
Bodies.C1.Vectors.V0.sP=[1,0,0]';
Bodies.C1.Vectors.V1.sP=[0,1,0]';
Bodies.C1.Vectors.V2.sP=[0,0,1]';

<span class="comment">% Body initial values</span>
Bodies.C1.r=[0,0.5697,-0.4951]';
Bodies.C1.r_d=[0,0.1330,0.0187]';
Bodies.C1.r_dd=[0,-0.0057,0.0356]';
Bodies.C1.p=[-0.7548,0.6560,0,0]';
Bodies.C1.p_d=[-0.0881,-0.1014,0,0]';
Bodies.C1.w=[0.2686,0,0]';
Bodies.C1.wp=[0,0,0]';
Bodies.C1.np=[0,0,0]';
Bodies.C1.exists=true;

<span class="comment">%Body C2 a Rod</span>
<span class="comment">%%Geometry</span>
Bodies.C2.geo.m=1; <span class="comment">% rod mass</span>
Bodies.C2.geo.h=1; <span class="comment">% rod length</span>
Bodies.C2.geo.r=1; <span class="comment">% rod radius</span>
Bodies.C2.flexible=false;

<span class="comment">% Inertia tensor for body C2</span>
Bodies.C2.geo.JP=diag([1/12*(Bodies.C2.geo.m*(3*Bodies.C2.geo.r^2+Bodies.C2.geo.h^2)),1/2*(Bodies.C2.geo.m*Bodies.C2.geo.r^2),<span class="keyword">...</span>
     1/12*(Bodies.C2.geo.m*(3*Bodies.C2.geo.r^2+Bodies.C2.geo.h^2))]);

<span class="comment">%List of points in body C2</span>
Bodies.C2.PointsList={<span class="string">'P2'</span>,<span class="string">'P3'</span>};

Bodies.C2.Points.P2.sPp=[0,-2.5,0]';
Bodies.C2.Points.P3.sPp=[0,2.5,0]';

<span class="comment">%List of vectors in body C3</span>
Bodies.C2.VectorsList={<span class="string">'V0'</span>,<span class="string">'V1'</span>,<span class="string">'V2'</span>};
Bodies.C2.Vectors.V0.sP=[1,0,0]';
Bodies.C2.Vectors.V1.sP=[0,1,0]';
Bodies.C2.Vectors.V2.sP=[0,0,1]';

<span class="comment">% Body initial values</span>
Bodies.C2.r=[0,3.0898,-0.4951]';
Bodies.C2.r_d=[0,0.2698,0.0187]';
Bodies.C2.r_dd=[0,-0.0044,0.0356]';
Bodies.C2.p=[0.9950,0.0995,0,0]';
Bodies.C2.p_d=[0.0004,-0.0038,0,0]';
Bodies.C2.w=[-0.0076,0,0]';
Bodies.C2.wp=[0,0,0]';
Bodies.C2.np=[0,0,0]';
Bodies.C2.exists=true;

<span class="comment">%Body C3 a Rod</span>
<span class="comment">%%Geometry</span>
Bodies.C3.geo.m=3; <span class="comment">% rod mass</span>
Bodies.C3.geo.h=1; <span class="comment">% rod length</span>
Bodies.C3.geo.r=1; <span class="comment">% rod radius</span>
Bodies.C3.flexible=false;

<span class="comment">% Inertia tensor for body C3</span>
Bodies.C3.geo.JP=diag([1/12*(Bodies.C3.geo.m*(3*Bodies.C3.geo.r^2+Bodies.C3.geo.h^2)),1/2*(Bodies.C3.geo.m*Bodies.C3.geo.r^2),<span class="keyword">...</span>
     1/12*(Bodies.C3.geo.m*(3*Bodies.C3.geo.r^2+Bodies.C3.geo.h^2))]);

<span class="comment">%List of points in body C3</span>
Bodies.C3.PointsList={<span class="string">'P3'</span>,<span class="string">'A'</span>};

Bodies.C3.Points.P3.sPp=[0,-0.5,0]';
Bodies.C3.Points.A.sPp=[0,1,0]';
<span class="comment">%List of vectors in body C3</span>
Bodies.C3.VectorsList={<span class="string">'V0'</span>,<span class="string">'V1'</span>,<span class="string">'V2'</span>};
Bodies.C3.Vectors.V0.sP=[-1,0,0]';
Bodies.C3.Vectors.V1.sP=[0,-1,0]';
Bodies.C3.Vectors.V2.sP=[0,0,-1]';
Bodies.C3.fLL=[0,0,0]';

<span class="comment">% Body initial values</span>
Bodies.C3.r=[0,6.0403,0]';
Bodies.C3.r_d=[0,0.2735,0]';
Bodies.C3.r_dd=[0,0.0026,0]';
Bodies.C3.p=[1,0,0,0]';
Bodies.C3.p_d=[0,0,0,0]';
Bodies.C3.w=[0,0,0]';
Bodies.C3.wp=[0,0,0]';
Bodies.C3.np=[0,0,0]';
Bodies.C3.exists=true;
</pre>

<h2>System dynamic constrains <a name="3"></a></h2>

<pre class="codeinput"><span class="comment">%Ground joint</span>

Joints.Fix.type=<span class="string">'Fix'</span>;  <span class="comment">% fix body in the space</span>
Joints.Fix.body_1=<span class="string">'Ground'</span>; <span class="comment">% body identifier</span>

<span class="comment">%Sherical joint linking body C1 and body C2</span>
Joints.J1.type=<span class="string">'Rev2'</span>;  <span class="comment">% spherical joint between body_1 and body_2</span>
Joints.J1.body_1=<span class="string">'Ground'</span>; <span class="comment">% body_1 identifier</span>
Joints.J1.body_2=<span class="string">'C1'</span>; <span class="comment">% body_2 identifier</span>
Joints.J1.point=<span class="string">'P1'</span>;  <span class="comment">% point identifier</span>
Joints.J1.vector1=<span class="string">'V0'</span>; <span class="comment">% vector identifier</span>
Joints.J1.vector11=<span class="string">'V1'</span>; <span class="comment">% vector identifier</span>
Joints.J1.vector12=<span class="string">'V2'</span>; <span class="comment">% vector identifier</span>

<span class="comment">% Revolute joint linking body C2 and body C3</span>
Joints.J2.type=<span class="string">'Rev2'</span>;  <span class="comment">% revolute joint between body_1 and body_2</span>
Joints.J2.body_1=<span class="string">'C1'</span>; <span class="comment">% body_1 identifier</span>
Joints.J2.body_2=<span class="string">'C2'</span>; <span class="comment">% body_2 identifier</span>
Joints.J2.point=<span class="string">'P2'</span>;  <span class="comment">% point identifier</span>
Joints.J2.vector1=<span class="string">'V0'</span>; <span class="comment">% vector identifier</span>
Joints.J2.vector11=<span class="string">'V1'</span>; <span class="comment">% vector identifier</span>
Joints.J2.vector12=<span class="string">'V2'</span>; <span class="comment">% vector identifier</span>

<span class="comment">% Revolute joint linking body C2 and body C3</span>
Joints.J3.type=<span class="string">'Rev2'</span>;  <span class="comment">% revolute joint between body_1 and body_2</span>
Joints.J3.body_1=<span class="string">'C2'</span>; <span class="comment">% body_1 identifier</span>
Joints.J3.body_2=<span class="string">'C3'</span>; <span class="comment">% body_2 identifier</span>
Joints.J3.point=<span class="string">'P3'</span>;  <span class="comment">% point identifier</span>
Joints.J3.vector1=<span class="string">'V0'</span>; <span class="comment">% vector identifier</span>
Joints.J3.vector11=<span class="string">'V1'</span>; <span class="comment">% vector identifier</span>
Joints.J3.vector12=<span class="string">'V2'</span>; <span class="comment">% vector identifier</span>

<span class="comment">% Slide linking body C3 and Ground</span>
Joints.Slide.type=<span class="string">'FixSlide'</span>;  <span class="comment">% fix body in the space</span>
Joints.Slide.body_1=<span class="string">'C3'</span>; <span class="comment">% body identifier</span>

 Motor.Chank.type=<span class="string">'linear'</span>;
 Motor.Chank.body=<span class="string">'C1'</span>;
 Motor.Chank.Point=<span class="string">'P2'</span>;
 Motor.Chank.force=[0,0,0.001]';

<span class="comment">% Tansport Multibody system information</span>


World.nbodies = length(BodyList);  <span class="comment">% number of bodies in the system</span>
World.njoints = length(JointList); <span class="comment">% number of joints in the system</span>
World.nmotors = length(Motors); <span class="comment">% number of motors in the system</span>
World.NNodes  = 0 ;            <span class="comment">% count number of nodes in the system</span>
World.Msize   = World.NNodes*6+World.nbodies*6; <span class="comment">% mass matrix size</span>
</pre>

<h2>Mass matrix assembly <a name="4"></a></h2>

<pre class="codeinput">y_d=[];

nbodies=length(BodyList);
World.M=zeros(nbodies*6);

<span class="keyword">for</span> indexE=1:nbodies
    BodyName=BodyList{indexE};
    Bodies.(BodyName).g=World.gravity;
    O=zeros(3,3);
    index=(indexE-1)*6+1;

    Bodies.(BodyName).index=index; <span class="comment">% body index in the mass matrix</span>
    Bodies.(BodyName).forca=[];
    <span class="comment">% recursive definition for the initial force</span>
    y_d=[y_d; Bodies.(BodyName).r;Bodies.(BodyName).p;Bodies.(BodyName).r_d;Bodies.(BodyName).w];
<span class="keyword">end</span>
</pre>

<h2>Start simulation <a name="5"></a></h2>

<pre class="codeinput"><span class="comment">% set integration parameters</span>
t0=0;    <span class="comment">% Initial time</span>
t=20.00; <span class="comment">% Final time</span>
step=0.001; <span class="comment">% Time-step</span>


tspan = [t0:step:t];

<span class="comment">% Set integrator and its parameters</span>

fprintf(<span class="string">'\n\n ODE45\n\n'</span>)
tol=1e-5;
options=odeset(<span class="string">'RelTol'</span>,tol,<span class="string">'Stats'</span>,<span class="string">'on'</span>,<span class="string">'OutputFcn'</span>,@odeOUT);

tic
[T, yT]= ode45(@updateaccel, tspan, y_d, options);
timeode45=toc
</pre><pre class="codeoutput">

 ODE45

252 successful steps
0 failed attempts
1513 function evaluations

timeode45 =

    4.7749
</pre>

<h2>Output <a name="6"></a></h2>

<p>Graphic output: Orthogonal projections of each body</p>

<pre class="codeinput">fig=figure;
<span class="keyword">for</span> index=1:nbodies
    BodyName=BodyList{index};
    plot(yT(:,(index-1)*13+2), yT(:,(index-1)*13+3))

    hold <span class="string">on</span>
<span class="keyword">end</span>
xlabel(<span class="string">'y'</span>),ylabel(<span class="string">'z'</span>)
legend(<span class="string">'position y'</span>,<span class="string">'position z'</span>)
<span class="comment">% print(fig,'Position y z','-dpng')</span>
hold <span class="string">off</span>

fig=figure;
<span class="keyword">for</span> index=1:nbodies
    BodyName=BodyList{index};
    plot(yT(:,(index-1)*13+1), yT(:,(index-1)*13+3))
    hold <span class="string">on</span>
<span class="keyword">end</span>
xlabel(<span class="string">'x'</span>),ylabel(<span class="string">'z'</span>)
legend(<span class="string">'position x'</span>,<span class="string">'position z'</span>)
<span class="comment">% print(fig,'Position x z','-dpng')</span>
hold <span class="string">off</span>

fig=figure;
<span class="keyword">for</span> index=1:nbodies
    BodyName=BodyList{index};
    plot(yT(:,(index-1)*13+1), yT(:,(index-1)*13+2))
    hold <span class="string">on</span>
<span class="keyword">end</span>
xlabel(<span class="string">'x'</span>),ylabel(<span class="string">'y'</span>)
legend(<span class="string">'position x'</span>,<span class="string">'position y'</span>)
<span class="comment">% print(fig,'Position x z','-dpng')</span>
hold <span class="string">off</span>

fig=figure;
<span class="keyword">for</span> index=1:nbodies
    BodyName=BodyList{index};
    plot(yT(:,(index-1)*13+1), yT(:,(index-1)*13+2))
    hold <span class="string">on</span>
<span class="keyword">end</span>
xlabel(<span class="string">'x'</span>),ylabel(<span class="string">'y'</span>)
legend(<span class="string">'position x'</span>,<span class="string">'position y'</span>)
<span class="comment">% print(fig,'Position x z','-dpng')</span>
hold <span class="string">off</span>
</pre><img vspace="5" hspace="5" src="images/slider_crank_02.png" alt=""> 
<img vspace="5" hspace="5" src="images/slider_crank_03.png" alt="">
 <img vspace="5" hspace="5" src="images/slider_crank_04.png" alt=""> 
<img vspace="5" hspace="5" src="images/slider_crank_05.png" alt="">
 <p>Graphic output:Velocity of body 3 c-of-m</p><pre class="codeinput">indexE=3;
figure; plot(T, yT(:,indexE*13+9));
xlabel(<span class="string">'T'</span>),ylabel(<span class="string">'slider y_d [m/s]'</span>)
<span class="comment">%print(fig,'velocity x','-dpng')</span>
hold <span class="string">off</span>
</pre><img vspace="5" hspace="5" src="images/slider_crank_06.png" alt="">
 <p>Graphic output: Position of body 3 c-of-m</p><pre class="codeinput">indexE=3;
figure; plot(T, yT(:,indexE*13+2));
xlabel(<span class="string">'T'</span>),ylabel(<span class="string">'slider y [m]'</span>)
<span class="comment">%print(fig,'position y','-dpng')</span>
hold <span class="string">off</span>
</pre><img vspace="5" hspace="5" src="images/slider_crank_07.png"  alt=""> 

<p>Graphic output:Velocity of body 3 c-of-m</p><pre class="codeinput">figure; plot(Simulation.C3.vel(2,:)')
xlabel(<span class="string">'Interation'</span>),ylabel(<span class="string">'slider y_d [m/s]'</span>)
</pre><img vspace="5" hspace="5" src="images/slider_crank_08.png" alt=""> 

<p>Graphic output: acceleration of body 3 c-of-m</p><pre class="codeinput">figure; plot(Simulation.C3.acc(2,:)')
xlabel(<span class="string">'Interation'</span>),ylabel(<span class="string">'slider y_dd [m/s]'</span>)
</pre><img vspace="5" hspace="5" src="images/slider_crank_09.png" alt=""> 

<p>Graphic output: Error on thr system constrains</p><pre class="codeinput">fig=figure;plot( Err)
xlabel(<span class="string">'iteration'</span>),ylabel(<span class="string">'Error'</span>)
</pre><img vspace="5" hspace="5" src="images/slider_crank_10.png" alt=""> 

<p>Graphic output:  System kinetic Energy</p><pre class="codeinput">fig=figure; plot(Ke)
xlabel(<span class="string">'iteration'</span>),ylabel(<span class="string">'Ke'</span>)

<span class="comment">% save('Graph.mat','yT','ListaCorpos','Corpo');</span>
</pre><img vspace="5" hspace="5" src="images/slider_crank_11.png"  alt="">
 <p class="footer"><br><a href="http://www.mathworks.com/products/matlab/">Published with MATLAB&reg; R2014a</a><br></p></div>
