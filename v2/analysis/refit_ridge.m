function refit_ridge
% Refit the primary comparison using the saved fruit splits and original inner folds.
T=readmatrix('../data/intact.csv','NumHeaderLines',1);
O=readmatrix('../data/predictions.csv','NumHeaderLines',1);
I=readmatrix('../data/inner_folds.csv');
assert(isequal(I(:,1),T(:,1)) && isequal(size(T),[359 153]))
wl=650:2:950;r=windows();L=logspace(-5,5,101);y=T(:,2);
P=zeros(359,6,5);Z=cell(1,6);
for m=1:6,Z{m}=prep(T(:,2+find(wl>=r(m,1)&wl<=r(m,2))));end
for j=1:5
 o=O(O(:,3)==j,:);g=o(:,2);w=o(:,6);
 assert(isequal(o(:,1),T(:,1)) && max(abs(o(:,5)-y))<1e-10)
 assert(max(abs(accumarray(g,w)-ones(95,1)))<1e-10)
 for k=1:5
  fold=I(:,1+5*(j-1)+k);assert(isequal(fold==0,o(:,4)==k))
  assert(size(unique([g fold],'rows'),1)==95)
  for m=1:6
   loss=zeros(1,101);
   for h=[1:5 0]
    va=fold==h;tr=fold~=0 & ~va;
    [B,b]=coef(Z{m}(tr,:),y(tr),w(tr),L);Y=Z{m}(va,:)*B+b;
    if h>0
     loss=loss+sum(w(va).*(Y-y(va)).^2,1);
    else
     [~,q]=min(loss);P(va,m,j)=Y(:,q);
    end
   end
  end
 end
 diffmax=max(abs(P(:,:,j)-o(:,18:23)),[],'all');
 fprintf('Repeat %d maximum absolute ridge prediction difference %.4g\n',j,diffmax)
 assert(diffmax<1e-6)
end
save('ridge_refit.mat','P')
end
function [B,b]=coef(X,y,w,L)
w=w/mean(w);mx=w'*X/sum(w);my=w'*y/sum(w);U=(X-mx).*sqrt(w);Y=(y-my).*sqrt(w);
scale=sqrt(sum(U.^2)/(sum(w)-sum(w.^2)/sum(w)));scale(scale<eps)=1;
[A,S,V]=svd(U./scale,'econ');d=diag(S);B=(V*((A'*Y).*d./(d.^2+L)))./scale';
b=my-mx*B;
end
