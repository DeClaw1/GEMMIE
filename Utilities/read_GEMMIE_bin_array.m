function G=read_GEMMIE_bin_array(fname)
	fname
    fd=fopen(fname,"r");
    N1=fread(fd,1,'int32');
	N=abs(N1)
	if (N1<0) 
		M=fread(fd,N,'int32');
		A=fread(fd,prod(M),'double');
		fclose(fd);    
		G=reshape(A,M);
	else
		M=fread(fd,N,'int32');
		A=fread(fd,2*prod(M),'double');
		fclose(fd);    
		A=complex(A(1:2:end),A(2:2:end));
		G=reshape(A,M);
	end
end 
