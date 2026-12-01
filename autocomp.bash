_vg_complete()
{
	 local cur prev
	 COMPREPLY=()
	 cur="${COMP_WORDS[COMP_CWORD]}"
	 opts="add align annotate augment autoindex bench-dist-query benchmark call chains chunk circularize clip cluster combine concat construct convert deconstruct dedup depth describe dotplot filter find gamcompare gampcompare gamsort gbwt genotype giraffe giraffe-server haplotypes help ids index inject kmers map mask mcmc minimizer mod mpmap pack paths primers prune rna rymer safari sim simplify snarls sort stats surject test trace translate unitigs validate vectorize version view zipcode"
	 
	 if [ $COMP_CWORD -eq 1 ]
	 then
		  COMPREPLY=( $(compgen -W "${opts}" -- ${cur}) )
	 else
		  COMPREPLY=( $(compgen -W "$(ls)" -- $cur) )
	 fi
	 return 0
}
complete -o nospace -F _vg_complete vg
