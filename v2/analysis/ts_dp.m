function p=ts_dp(y,test,minpts)
% Original contiguous SSE objective. Compute shared DP prefixes once for K=2:8.
n=numel(y);a=[0;cumsum(y(:))];b=[0;cumsum(y(:).^2)];
if nargin<3,minpts=15;end
len=(0:n)-(0:n)';D=max(0,b'-b-(a'-a).^2./max(len,1));D(len<minpts)=Inf;
cost=D(1,:);path=zeros(8,n+1);br=nan(7,7);r=zeros(7,5);edges=cell(7,1);
for k=2:min(8,floor(n/minpts))
 [cost,path(k,:)]=min(D+cost',[],1);e=n+1;
 for j=k:-1:2,e=[path(j,e(1)),e];end
 br(k-1,1:k-1)=647+2*e(1:end-1);edges{k-1}=[1 e];sse=cost(end);h=2*k-1;
 aic=n*log(sse/n)+2*h;err=NaN;
 if nargin>1 && ~isempty(test)
  z=[1 e];pred=repelem(diff(a(z))./diff(z)',diff(z)');
  err=sqrt(mean((pred(:)-test(:)).^2));
 end
 r(k-1,:)=[sse n*log(sse/n)+h*log(n) aic+2*h*(h+1)/(n-h-1) 1-sse/sum((y-mean(y)).^2) err];
end
r(floor(n/minpts):end,:)=NaN;
[~,k]=min(r(:,2),[],'omitnan');p=struct('b',br,'edges',{edges},'r',r,'best',k+1);
end
