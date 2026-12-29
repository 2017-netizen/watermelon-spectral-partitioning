function slice_one
z=load('data.mat','Xslice','treatment');z.X=z.Xslice;z.t=z.treatment;ix=[true(size(z.t)),z.t>1];
wl=650:2:950;r=windows();W=zeros(151,5);for k=1:5,q=wl>=r(1+k,1)&wl<=r(1+k,2);W(q,k)=1/sum(q);end
res=[];rows=[];all={};
for k=1:2
 X=z.X(ix(:,k),:);t=z.t(ix(:,k));n=numel(t);[~,~,~,y]=ts_effect(X,t);ref=y'*W;
 p=ts_dp(y);a=p.b(4,1:4);if n==402,assert(isequal(a,[691 723 753 825]));end
 rng(20260817,'twister');A=zeros(500,5);B=zeros(500,4);H=zeros(500,4);
 for i=1:500
  tr=[];va=[];
  for f=unique(t)'
   g=find(t==f);j=randi(numel(g),numel(g),1);tr=[tr;g(j)];va=[va;setdiff(g,g(j))];
  end
  assert(isempty(intersect(tr,va)));[~,~,~,y1]=ts_effect(X(tr,:),t(tr));[~,~,~,y2]=ts_effect(X(va,:),t(va));
  u=ts_dp(y1,y2);A(i,:)=y1'*W;B(i,:)=u.b(4,1:4);
  H(i,:)=[u.best u.r(3,5) u.r(4,5) u.r(3,5)-u.r(4,5)];
 end
 v=A(:,4)-A(:,5);z4=ref(4);z5=ref(5);freq=sum(A(:,4)==min(A,[],2));
 res(end+1,:)=[n 1 z4 z5 z4-z5 100*(1-z4/z5) prctile(v,[2.5 97.5]) sum(v<0) freq];
 rows(end+1,:)=[n p.best p.r(4,2) a mean(H(:,2:4)) prctile(H(:,4),[2.5 97.5]) reshape(prctile(B,[2.5 97.5]),1,[])];
 all{k}=[n*ones(500,1) (1:500)' A B H];disp(res(end,:))
end
assert(isequal(res(:,1)',[402 292])&&res(1,9)==500 && res(2,9)==341)
writematrix(res,'slice_response.csv');writematrix(rows,'slice_partition.csv');writematrix(vertcat(all{:}),'slice_bootstrap.csv');disp('SINGLE RECORD DONE')
end