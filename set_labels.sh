#!/bin/sh

fname=`  grep 'Formulas from' <$1  | awk '{print $3}' `
fname=${fname/.pdf/}
#pdflatex $fname >/dev/null 2>/dev/null
#pdflatex $fname >/dev/null 2>/dev/null
echo $fname
fname=$fname.aux
awk -i inplace   -v fname=$fname 'BEGIN{
		FS="{";
		while ((getline str < fname) > 0){
			split(str,arr,"[{}]");
			if (arr[1]=="\\newlabel"){
				gsub(/ /, "", arr[2]);
				gsub(/ /, "", arr[5]);
				labels[arr[2]]="("arr[5]")"
			}
		}
		close(fname)
	}
	{
		if ($1 ~ /.*\\eqref/){
			split($0,a1,"[{}]");
			gsub(/ /, "", a1[2]);
			n=split(a1[2],a,",");
			m=split(a[1],a2,"-");
			s=labels[a2[1]];
			for (i=2;i<=m;i++){
				s=s" -- "labels[a2[i]]
			} 
			for (i=2;i<=n;i++){
				m=split(a[i],a2,"-");
				s1=labels[a2[1]];
				for (j=2;i<=m;i++){
					s1=s1" -- "labels[a2[j]]
				} 
				s=s", "s1
			}
			split($0,b1,"}");
			print b1[1]"}  "s
		}else{
			print $0
		}
	}'  $1
