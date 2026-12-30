## -*- texinfo -*-
## @deftypefn  {} {} RegularizationExample4.m
##
## This is a demo file  inside the `doc/Examples/Regularization/` directory@*
## Find the description in the documentation FEMdoc.pdf
##
## @end deftypefn

R1 = 1; R2 = 0.8; Shift = 0.13; Area = 0.2;
data = [0,0.99*R1,1;0,-0.99*R1,-1];
angles = linspace(0,2*pi,200)'; angles = angles(2:end);
MeshContour = [R1*cos(angles),R1*sin(angles),-2*ones(size(angles))];
Hole.name = 'Hole'; Hole.point = [0,0];
Hole.border = [R2*cos(angles)+Shift,R2*sin(angles),-2*ones(size(angles))];
Mesh = CreateMeshTriangle('Domain',MeshContour,Area,Hole);
Mesh = MeshUpgrade(Mesh,'Hermite');

lambda1 = 1e-2; lambda2 = 1e-3;
[u,data_valid] = FEMregularization2D(Mesh,data,lambda1,lambda2);
[MeshLin,uLin] = MeshHermite2Linear(Mesh,u);
figure(1); FEMtrimesh(MeshLin,uLin); xlabel('x'); ylabel('y'); zlabel('u')
           hold on; plot3(data(:,1),data(:,2),data(:,3),"*b",
                         data_valid(:,1),data_valid(:,2),data_valid(:,3),"+g"); hold off
figure(2); FEMtricontour(MeshLin,uLin,50); hold on; xlim tight; ylim tight
            plot([MeshContour(:,1);MeshContour(1,1)],
                 [MeshContour(:,2);MeshContour(1,2)],'k',
                 [Hole.border(:,1);Hole.border(1,1)],
                 [Hole.border(:,2);Hole.border(1,2)],'k');
                 hold off; axis equal

[ux,uy] = FEMEvaluateGradient(MeshLin,uLin); slope = sqrt(ux.^2+uy.^2);
figure(3); FEMtrimesh(MeshLin,slope); xlabel('x'); ylabel('y'); zlabel('slope')

