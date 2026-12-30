## -*- texinfo -*-
## @deftypefn  {} {} RegularizationExample3.m
##
## This is a demo file  inside the `doc/Examples/Regularization/` directory@*
## Find the description in the documentation FEMdoc.pdf
##
## @end deftypefn

data = [1.25,0.1,0;1.1,0.2,0;1.4,0.2,0;0.1,1.25,1;0.2,1.1,1;0.2,1.4,1];
Area = 0.005; H1 = 0.8; H2 = 0.5;
MeshContour =  [1,0,-2;1.5,0,-2;1.5,H2,-2;H2,1.5,-2;0,1.5,-2;0,1,-2;H1,1,-2;1,H1,-2];
Mesh = CreateMeshTriangle('Domain',MeshContour,Area);
Mesh = MeshUpgrade(Mesh,'Hermite');

lambda1 = 0; lambda2 = 1;
[u,data_valid] = FEMregularization2D(Mesh,data,lambda1,lambda2);
figure(1); FEMtrimesh(Mesh,u); xlabel('x'); ylabel('y'); zlabel('u')
           hold on; plot3(data(:,1),data(:,2),data(:,3),"*b",
                         data_valid(:,1),data_valid(:,2),data_valid(:,3),"+g"); hold off
figure(11); FEMtricontour(Mesh,u,50); hold on; xlim tight; ylim tight
            plot([MeshContour(:,1);MeshContour(1,1)],
                 [MeshContour(:,2);MeshContour(1,2)],'k'); hold off

lambda1 = 1; lambda2 = 0.01;
[u2,data_valid2] = FEMregularization2D(Mesh,data,lambda1,lambda2);
figure(2); FEMtrimesh(Mesh,u2); xlabel('x'); ylabel('y'); zlabel('u')
           hold on; plot3(data(:,1),data(:,2),data(:,3),"*b",
                         data_valid2(:,1),data_valid2(:,2),data_valid2(:,3),"+g"); hold off
figure(12); FEMtricontour(Mesh,u2,50); hold on; xlim tight; ylim tight
            plot([MeshContour(:,1);MeshContour(1,1)],
                 [MeshContour(:,2);MeshContour(1,2)],'k'); hold off 
