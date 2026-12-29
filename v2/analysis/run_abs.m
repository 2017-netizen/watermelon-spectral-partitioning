function run_abs
fprintf('MATLAB %s\n',version)
D='data.mat';
load(D,'X','b','t','s','f','wl','A','B')
ranges=[650 690;692 722;724 752;754 824;826 950];W=double(wl'>=ranges(:,1)'&wl'<=ranges(:,2)');W=W./sum(W);assert(all(sum(W>0)==[21 16 15 36 63]))
N=5000;seed=20260817;rng(seed,'twister')
% difference of treatment-specific mean spectra (5 mm minus 1 mm)
m1=mean(A);m5=mean(B);ref=m5-m1;delta=zeros(N,151);rs=zeros(500,5);
for j=1:N
 x=A(randi(150,150,1),:);y=B(randi(142,142,1),:);delta(j,:)=mean(y)-mean(x);
 if j<=500
  [~,~,~,v]=ts_effect([x;y],[2*ones(150,1);3*ones(142,1)]);rs(j,:)=v'*W;
 end
end
assert(sum(rs(:,4)<rs(:,5))==341)
writematrix(rs,'two_treatment_response.csv')
writematrix([wl',m1',m5',ref',abs(ref)',pct(delta)],'slice_wl.csv')
D=[ref;delta];absD=abs(D)*W;val=D*W;
writematrix([(0:N)',absD,val,absD(:,4)-absD(:,5),100*(1-absD(:,4)./absD(:,5))],'slice_draw.csv')
for n=[500 5000]
 out=summary(D(1:n+1,:),W);
 writematrix(out,sprintf('slice%d.csv',n));
 fprintf('slice %d\n',n);disp(out(:,1:8))
end
assert(abs(100*(1-absD(1,4)/absD(1,5))-80.54737699)<1e-6)
% Regress raw fruit-mean absorbance on thickness or group at each wavelength
g=double(t>5.85);assert(sum(g)==34 && size(X,1)==70)
Z=double(b==(1:6));C=[Z,s-mean(s)];assert(rank(C)==7)
des=[];
for j=0:6
 u=(b==j|j==0);des(end+1,:)=[j sum(u) sum(u&~g) sum(u&g) min(t(u)) median(t(u)) max(t(u)) mean(s(u)) std(s(u))];
end
writematrix(des,'batches.csv');disp(des)
Ythin=mean(X(g==0,:));Ythick=mean(X(g==1,:));
writematrix([wl' Ythin' Ythick' (Ythick-Ythin)'],'means.csv')
for mode=1:2
 if mode==1,x=t;strata=b;name='slope';else,x=g;strata=b+6*g;name='group';end
 rng(seed,'twister');H=ones(N+1,70);
 for j=unique(strata)'
  k=find(strata==j);n=numel(k);u=randi(n,n,N);
  H(2:end,k)=accumarray([repelem((1:N)',n),u(:)],1,[N,n]);
 end
 assert(all(sum(H,2)==70))
 beta=zeros(N+1,70,3);
 for j=1:N+1
  w=H(j,:)';assert(sum(w)==70)
  for a=1:3
   if a==1,r=x-(w'*x)/70;
   else
    if a==2,CC=Z;else,CC=C;end
    r=x-CC*((CC'*(w.*CC))\(CC'*(w.*x)));
   end
   assert(r'*(w.*r)>1e-8);beta(j,:,a)=(r.*w/(r'*(w.*r)))';
  end
 end
 for a=1:3
  val=beta(:,:,a)*X;
  if a==1,raw=val(1,:);elseif a==2,bat=val(1,:);end
  out=summary(val,W);
  if mode==2&&a==1,assert(max(abs(raw-Ythick+Ythin))<1e-9);end
  writematrix(out,sprintf('%s%d.csv',name,a));
  vals=abs(val)*W;
  writematrix([(0:N)',vals,val*W,vals(:,4)-vals(:,5)],sprintf('%s_draw%d.csv',name,a));
  fprintf('%s stage %d\n',name,a);disp(out([4:6],:))
 end
 fit=C*(C\X);u=X-fit;r=x-C*(C\x);cor=(r'*u)./sqrt((r'*r)*sum(u.^2));
 model=[C,x]\X;assert(max(abs(model(end,:)-val(1,:)))<1e-8)
 % Exploratory Freedman-Lane residual permutation at whole fruit level within batch
 rng(seed,'twister');pr=zeros(N,70);
 for j=1:6
  k=find(b==j);[~,ord]=sort(rand(N,numel(k)),2);pr(:,k)=k(ord);
 end
 nul=r(pr)*u/(r'*r);obs=val(1,:);P=abs(nul)*W;test=abs(obs)*W;pp=(1+sum(P>=test,1))/(N+1);
 pmax=(1+sum(max(P,[],2)>=test,1))/(N+1);
 writematrix([wl' raw' bat' obs' pct(val(2:end,:)) cor' (1+sum(abs(nul)>=abs(obs)))'/(N+1)],sprintf('%s_wl.csv',name))
 writematrix([test' pp' pmax' (abs(cor)*W)' (cor*W)' std(X*W)'],sprintf('%s_test.csv',name))
 % sensitivity to exclusion of each batch
 L=[];
 for j=1:6
  k=b~=j;U=[C(k,[1:j-1,j+1:7]),x(k)];co=U\X(k,:);ab=abs(co(end,:))*W;
  L=[L;j sum(k) ab ab(4)-ab(5) co(end,:)*W];
 end
 writematrix(L,sprintf('%s_loo.csv',name));disp([test;pp;pmax]);disp(L(:,[1 6:8]))
 if mode==1
  % Sensitivity to adding a quadratic SSC term
  U=[C,(s-mean(s)).^2,t];cm=U\X;writematrix([abs(cm(end,:))*W,cm(end,:)*W],'quadratic.csv')
 end
end
writematrix([wl',X'*((1-g)/36),X'*(g/34)],'groupmeans.csv');disp('ANALYSIS OK')
end
function p=pct(Y)
p=prctile(Y,[2.5 97.5],1)';
end
function out=summary(M,W)
A=abs(M)*W;V=M*W;
A=[A A(:,4)-A(:,5) 100*(1-A(:,4)./A(:,5))];V=[V V(:,4)-V(:,5) nan(size(V,1),1)];
a=A(2:end,:);v=V(2:end,1:6);N=size(a,1);
out=[(1:7)' A(1,:)' pct(a) V(1,:)' [pct(v);nan nan] [mean(a(:,1:5)==min(a(:,1:5),[],2))';mean(a(:,6)<0);mean(a(:,7)>0)] [sum(a(:,1:5)==min(a(:,1:5),[],2))';sum(a(:,6)<0);sum(a(:,7)>0)] median(a)' repmat(N,7,1)];
end


