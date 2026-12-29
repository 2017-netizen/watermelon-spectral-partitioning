function output=prep(X)
s=std(X,0,2);s(s<eps)=1;X=(X-mean(X,2))./s;
[~,g]=sgolay(2,7);output=zeros(size(X));
for i=1:size(X,1)
 padded=[X(i,3:-1:1),X(i,:),X(i,end:-1:end-2)];
 d=conv(padded,g(:,2),'same');output(i,:)=d(4:end-3);
end
end



