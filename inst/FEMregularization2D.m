# Copyright (C) 2026 Andreas Stahel
## 
## This program is free software: you can redistribute it and/or modify it
## under the terms of the GNU General Public License as published by
## the Free Software Foundation, either version 3 of the License, or
## (at your option) any later version.
## 
## This program is distributed in the hope that it will be useful, but
## WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
## 
## You should have received a copy of the GNU General Public License
## along with this program.  If not, see
## <https://www.gnu.org/licenses/>.

## -*- texinfo -*- 
## @deftypefn {Function File} {[@var{u},@var{data_valid}] =} FEMregularization2D (@var{mesh}, @var{data}, @var{lambda1},@var{lambda2})
##
## Apply a Tikhonov regularization, the functional to be minimized is@*
## @var{F} = @var{FD} + @var{lambda1} * @var{F1} + @var{lambda2} * @var{F2} @*
##   = sum_(i=1)^M (y_i-u(x_i))^2 +@*
##  + @var{lambda1} * dintegral (du/dx)^2+(du/dy)^2 dA +@*
##  + @var{lambda2} * dintegral (d^2u/dx^2)^2+(d^2u/dy^2)^2+2*(d^2u/dxdy) dA
##
## With @var{lambda1} = 0 and @var{lambda2}>0 this leads to a thin plate smoothing spline.
##
## Parameters:
## @itemize
## @item @var{mesh} is a Hermite mesh descibing the domain
## @item @var{data} is a M*3 matrix with the (x,y) values in the first two columns and the z values in the third column.@*
## Only data points strictly inside the @var{mesh} are used
## @item @var{lambda1} >= 0 is the value of the first regularization parameter
## @item @var{lambda2} > 0 is the value of the second regularization parameter
## @end itemize
##
## Return values:
## @itemize
## @item @var{u} are the values of the regularized approximation to the @var{data} evaluated on the @var{mesh}.
## @item @var{data_valid} returns the coordinates of the data points used and the values of the regularized function at these points
## @end itemize
## @seealso {tpaps, regularization, regularization2D}
## @end deftypefn

## Author: Andreas Stahel <andreas.stahel@gmx.com>
## Created: 2026-12-09

function [u,data_valid] = FEMregularization2D (mesh, data, lambda1, lambda2)
if (!strcmp(tolower(mesh.type),'hermite'))
  error("GenerateRegularizationMatrices: the mesh has to be of type  Hermite")
endif

xint = data(:,1); yint = data(:,2); zint = data(:,3);
x = mesh.nodes(:,1);  y = mesh.nodes(:,2);
ind_elem = tsearch(x,y,mesh.elem(:,[1:3]),xint,yint);
indOK  = find(~isnan(ind_elem));
ind_elem = ind_elem(indOK);  % use only points inside of domain
xint = xint(indOK); yint = yint(indOK); zint = zint(indOK);
[IP,A1,A2] = GenerateRegularizationMatrices(mesh,xint,yint);
u = (IP'*IP + lambda1*A1 + lambda2*A2)\(IP'*zint);
if nargout>1
  data_valid = [xint,yint,IP*u];
endif
endfunction

%!demo
%! M = 100;
%! lambda1 = 0; lambda2 = 0.05;
%! x = 2*rand(M,1)-1;     y = 2*rand(M,1)-1;
%! z = x.*y + 0.1*randn(M,1);
%! data = [x,y,z]; NN =25;
%! Mesh = CreateMeshRect(linspace(-1,1,NN),linspace(-1,1,NN),-2,-2,-2,-2);
%! Mesh = MeshUpgrade(Mesh,'Hermite');
%! u = FEMregularization2D(Mesh,data,lambda1,lambda2);
%! FEMtrimesh(Mesh,u); xlabel('x'); ylabel('y');
%! hold on
%! plot3(data(:,1),data(:,2),data(:,3),'*b','Markersize',2)
%! hold off
%! view([30,30]);

%!demo
%! lambda1 = 0; lambda2 = 0.1; W = 1.5;
%! M = 4;  angles = [1:M]'/M*2*pi;  NN = 25;
%! data = zeros(M+1,3);  data(M+1,3) = 1;
%! data(1:M,1) = cos(angles); data(1:M,2) = sin(angles);
%! Mesh = CreateMeshRect(linspace(-W,W,NN),linspace(-W,W,NN),-2,-2,-2,-2);
%! Mesh = MeshUpgrade(Mesh,'Hermite');
%! u = FEMregularization2D(Mesh,data,lambda1,lambda2);
%! FEMtrimesh(Mesh,u); xlabel('x'); ylabel('y');
%! hold on
%! plot3(data(:,1),data(:,2),data(:,3),'*b','Markersize',2)
%! hold off
