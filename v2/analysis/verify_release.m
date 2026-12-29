function verify_release
% Run in this directory. Creates numerical outputs in the current working copy.
fprintf('MATLAB %s\n',version)
wl=650:2:950;
spectra=readmatrix('../figures/data/spectra.csv');
treatment=spectra(:,1);Xslice=spectra(:,2:end);
assert(isequal(accumarray(treatment,1),[110;150;142]))
A=Xslice(treatment==2,:);B=Xslice(treatment==3,:);
z=readcell('../data/market_fruit.csv');
f=string(z(2:end,1));b=cell2mat(z(2:end,2));t=cell2mat(z(2:end,3));s=cell2mat(z(2:end,4));X=cell2mat(z(2:end,6:end));
save('data.mat','X','b','t','s','f','wl','A','B','Xslice','treatment')
slice_one
run_abs
scale_check
confirm
refit_ridge
disp('RELEASE CHECK PASSED')
end
