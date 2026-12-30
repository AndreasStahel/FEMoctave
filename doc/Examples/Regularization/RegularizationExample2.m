## -*- texinfo -*-
## @deftypefn  {} {} RegularizationExample2.m
##
## This is a demo file  inside the `doc/Examples/Regularization/` directory@*
## Find the description in the documentation FEMdoc.pdf
##
## @end deftypefn

lambda1 = 0; lambda2 = 0.05;
N = 21; [xx,yy] = meshgrid(linspace(-1,+1,N));
function z = ff(x,y)
  k = 1;  %% first case
  %k = 9;  %% second case
  z = exp(-k*(x.^2+y.^2));
endfunction
zz = ff(xx,yy);

NN = 15; Mesh = CreateMeshRect(linspace(-1,1,NN),linspace(-1,2,NN),-2,-2,-2,-2,'Diag','alt');
Mesh = MeshUpgrade(Mesh,'Hermite');

u = FEMregularization2D(Mesh,[xx(:),yy(:),zz(:)],lambda1,lambda2);
[MeshLin,uLin] = MeshHermite2Linear(Mesh,u);
figure(1); FEMtrimesh(MeshLin,uLin);
           xlabel('x'); ylabel('y'); zlabel('u(x,y)'); view( -100,15)
zz = ff(MeshLin.nodes(:,1),MeshLin.nodes(:,2));
figure(2); FEMtrimesh(MeshLin,uLin-zz);
           xlabel('x'); ylabel('y'); zlabel('u(x,y)-f(x,y)'); view( -100,15)

