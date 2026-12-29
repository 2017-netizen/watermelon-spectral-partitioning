function scale_check
load('data.mat','X','s','b','f','t','wl','A','B')
W=double(wl'>=[650 692 724 754 826]&wl'<=[690 722 752 824 950]);W=W./sum(W);
N=5000;g=double(t>5.85);C=[double(b==(1:6)),s-mean(s)];
% Residual SD after regressing absorbance on batch and mean SSC (Table S2-11).
df = size(C,1) - rank(C);
assert(df == 63, 'Unexpected residual degrees of freedom for the 70 market fruits.')
for kk=1:2
 if kk==1,x=t;strata=b;name='slope';else,x=g;strata=b+6*g;name='group';end
 rng(20260817,'twister');H=ones(N+1,70);
 for j=unique(strata)'
  k=find(strata==j);n=numel(k);u=randi(n,n,N);
  H(2:end,k)=accumarray([repelem((1:N)',n),u(:)],1,[N,n]);
 end
 a=zeros(N+1,5);co=zeros(N+1,5);S=readmatrix([name '_draw3.csv']);
 for j=1:N+1
  w=H(j,:)';Z=[x,X];e=Z-C*((C'*(w.*C))\(C'*(w.*Z)));
  rx=e(:,1);ry=e(:,2:end);cr=(rx.*w)'*ry;vx=sum(w.*rx.^2);vy=sum(w.*ry.^2);
  a(j,:)=abs(cr./sqrt(vx*vy))*W;
  co(j,:)=abs(cr/vx)*W;
  if j==1
   v=readmatrix([name '_test.csv']);assert(max(abs(a(j,:)'-v(:,4)))<1e-8)
   sdMean = sqrt(vy/df)*W;
   assert(isequal(round(sdMean,5),[0.03305 0.09197 0.02579 0.00487 0.02221]))
   fprintf('Residual df: %d. Mean residual SD by interval: ',df); fprintf('%.5f ',sdMean); fprintf('\n');
   writematrix([wl',sqrt(vy/df)',(cr./sqrt(vx*vy))'],[name '_residuals.csv'])
  end
 end
 assert(max(abs(co-S(:,2:6)),[],'all')<1e-8)
 a=[a a(:,4)-a(:,5)];v=[a(1,:)' prctile(a(2:end,:),[2.5 97.5])'];disp(name);disp(v)
 writematrix(v,[name '_scale.csv']);writematrix(a,[name '_scale_draws.csv'])
end
% Additional whole-fruit diagnostics
m=[(1:70)' b t s g X*W];writematrix(m,'fruit_summary.csv')
v=double(b==(1:6));e=t-v*(v\t);disp('Thickness R2 of batch only, batch + SSC');disp([1-sum(e.^2)/sum((t-mean(t)).^2),1-sum((t-C*(C\t)).^2)/sum((t-mean(t)).^2)])
for h=0:1
 u=g==h;disp([sum(u) min(t(u)) median(t(u)) max(t(u)) mean(s(u)) std(s(u))])
end
disp('SCALE OK')
end
