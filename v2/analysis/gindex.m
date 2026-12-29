function [tr,va]=gindex(F,f)
tr=F.a;va=F.b;if f<6,va=tr(F.inner==f);tr=tr(F.inner~=f);end
end