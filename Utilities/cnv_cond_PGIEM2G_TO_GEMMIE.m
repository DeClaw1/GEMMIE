function cnv_cond_PGIM2G_TO_GEMMIE(fin, Nz, Nx, Ny, fout)
	sg=load(fin);
	sg=reshape(sg,[Nz, Nx, Ny]);
	write_conductivity_hdf5(sg, fname)
end
