## -*- texinfo -*-
## @deftypefn  {} {} RegularizationExample1.m
##
## This is a demo file  inside the `doc/Examples/Regularization/` directory@*
## Find the description in the documentation FEMdoc.pdf
##
## @end deftypefn

lambda1 = 0; lambda2 = 1;
M = 4; angles = [1:M]'/M*2*pi;
x = [cos(angles);0]; y = [sin(angles);0]; z = [zeros(M,1);1];
W = 1.5; NN = 21;
if 1  %% rectangular mesh
  Mesh = CreateMeshRect(linspace(-W,W,NN),linspace(-W,W,NN),-2,-2,-2,-2,'Diag','alt');
else  %% triangular Mesh
  Area = 4*(W/NN)^2;  %% leads to approximately the same number of DOF
  Mesh = CreateMeshTriangle('square', [-W,-W,-2;+W,-W,-2;+W,+W,-2;-W,+W,-2], Area);
endif

Mesh = MeshUpgrade(Mesh,'Hermite');
[IP,A1,A2] = GenerateRegularizationMatrices(Mesh,x,y);
u1 = (IP'*IP + lambda1*A1 + lambda2*A2)\(IP'*z);
figure(1); FEMtrimesh(Mesh,u1); xlabel('x'); ylabel('y'); zlabel('u')
           hold on; plot3(x,y,z,"*b",x,y,IP*u1,"+g"); hold off
Difference1 = mean(abs(IP*u1-z))
[MeshLin,u1Lin] = MeshHermite2Linear(Mesh,u1);
figure(11); FEMtricontour(MeshLin,u1Lin); xlim 'tight'; ylim 'tight'; colorbar

lambda2 = lambda2/10;
u2 = (IP'*IP + lambda1*A1 + lambda2*A2)\(IP'*z);
figure(2); FEMtrimesh(Mesh,u2); xlabel('x'); ylabel('y'); zlabel('u')
           hold on; plot3(x,y,z,"*b",x,y,IP*u2,"+g"); hold off
Difference2 = mean(abs(IP*u2-z))
[MeshLin,u2Lin] = MeshHermite2Linear(Mesh,u2);
figure(12); FEMtricontour(MeshLin,u2Lin); xlim 'tight'; ylim 'tight'; colorbar

lambda2 = lambda2/10;
u3 = (IP'*IP + lambda1*A1 + lambda2*A2)\(IP'*z);
figure(3); FEMtrimesh(Mesh,u3); xlabel('x'); ylabel('y'); zlabel('u')
           hold on; plot3(x,y,z,"*b",x,y,IP*u3,"+g"); hold off
Difference3 = mean(abs(IP*u3-z))
[MeshLin,u3Lin] = MeshHermite2Linear(Mesh,u3);
figure(13); FEMtricontour(MeshLin,u3Lin); xlim 'tight'; ylim 'tight'; colorbar


