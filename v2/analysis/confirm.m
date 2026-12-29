load data.mat
[m,s0,e,r]=ts_effect([A;B],[ones(150,1);2*ones(142,1)]);
p=sqrt(s0.^2*[149;141]/290);d=abs(m(:,2)-m(:,1));assert(max(abs(d./p-e))<1e-9)
limits=[650 690;692 722;724 752;754 824;826 950;748 824;748 826;828 950];
W=double(wl'>=limits(:,1)'&wl'<=limits(:,2)');W=W./sum(W);
out=[limits W'*[s0,p,d,e,rescale(e),r]];format long g;disp(out(:,[1 5:9]));writematrix(out,'confirm_sd.csv')
rng(20260817,'twister');U=zeros(5000,8);
for j=1:5000
 x=A(randi(150,150,1),:);y=B(randi(142,142,1),:);U(j,:)=abs(mean(y)-mean(x))*W;
end
u=readmatrix('slice_draw.csv');assert(max(abs(u(2:end,2:6)-U(:,1:5)),[],'all')<1e-10)
h=[];o=d'*W;
for n=[500 5000]
 for a=[4 6 7]
 b=5+3*(a==7);v=U(1:n,a)-U(1:n,b);h=[h;n,limits(a,:),limits(b,:),o(a),o(b),o(a)-o(b),prctile(v,[2.5 97.5]),sum(v<0),sum(U(1:n,a)<min(U(1:n,[1:3 b]),[],2))];
 end
end
writematrix(h,'confirm_boundary.csv');disp(h(:,8:11))

