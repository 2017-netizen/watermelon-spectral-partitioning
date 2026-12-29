function [m,s,e,y]=ts_effect(X,t)
u=unique(t);m=zeros(151,numel(u));s=m;n=zeros(numel(u),1);
for k=1:numel(u)
 a=X(t==u(k),:);m(:,k)=mean(a)';s(:,k)=std(a)';n(k)=size(a,1)-1;
end
e=(max(m,[],2)-min(m,[],2))./sqrt(max(s.^2*n/sum(n),eps));
y=rescale(sgolayfilt(rescale(e),2,11));
end
