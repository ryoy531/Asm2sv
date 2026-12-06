package Personal_asm2sv;

#---------------------------------------------------------------------
sub CombineVCF4inspectSV{
my $F = shift;

my $rl =<<"EOS";
##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##INFO=<ID=CONFLICT,Number=.,Type=String,Description="Sample names for which there are multiple paths in the graph with conflicting alleles">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Total number of alternate alleles in called genotypes">
##INFO=<ID=AF,Number=A,Type=Float,Description="Estimated allele frequency in the range (0,1]">
##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of samples with data">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">
##INFO=<ID=LV,Number=1,Type=Integer,Description="Level in the snarl tree (0=top level)">
##INFO=<ID=PS,Number=1,Type=String,Description="ID of variant corresponding to parent snarl">
##INFO=<ID=AT,Number=R,Type=String,Description="Allele Traversal as path in graph">
EOS

my $nrsid = {};
my $header_chrom;
foreach my $prefix (@{$F}){
	my @ERF = glob($prefix);
	foreach my $file (@ERF){
		open(my $fh, "<", $file) or die;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			$line =~ s/\"//g;
			
			if(! $line){
				next;
			}
			elsif($line =~ /\#/){
				if(! $header_chrom){
					$header_chrom = $line."\n";
				}
				next;
			}
			
			my @A = split(/\t/, $line);
			my $nA = @A;
			if($nA >= 9){
				$nrsid->{$A[0]}{$A[1]} .= $line."\n";
			}
		}
		close $fh;
	}
}

my @SID = keys(%{$nrsid});
@SID = sort {$a cmp $b} @SID;
my @sortedSID;
foreach my $sid (@SID){
	if($sid !~ /scaffold/i && $sid !~ /mitch/i && $sid !~ /chloro/i && $sid !~ /contig/i){
		push(@sortedSID, $sid);
	}
}
foreach my $sid (@SID){
	if($sid =~ /scaffold/i || $sid =~ /mitch/i || $sid =~ /chloro/i || $sid =~ /contig/i){
		push(@sortedSID, $sid);
	}
}
@SID = @sortedSID;

foreach my $sid (@SID){
	$rl .= "##"."contig=<ID=".$sid.">\n";
}
if($header_chrom){
	$rl .= $header_chrom;
}

foreach my $sid (@SID){
	my $htmp = $nrsid->{$sid};
	my @Pos = keys(%{$htmp});
	@Pos = sort {$a <=> $b} @Pos;
	foreach my $p (@Pos){
		$rl .= $nrsid->{$sid}{$p};
	}
}

return $rl;
}


#---------------------------------------------------------------------
sub Read_userSVlist{
my ($file, $hseqinfo, $hseq, $prefix, $flsrange) = @_;

print "! reading target SV list [$file]...\n";
open(my $fh, "<", $file);
my $AoSV = [];
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	if(! $line || $line !~ /\:/ || $line =~ /\#/){
		next;
	}
	
	my @A = split(/\:/, $line);
	if(defined $A[0] && $A[1]){
		if(! $hseq->{$A[0]}){
			print " - missing seq ID [$A[0]] in base fasta... (skip)\n";
			next;
		}
		elsif(! $hseqinfo->{seqID}{$prefix}{$A[0]}){
			print " - missing common seq ID for [$A[0]] of [$prefix]... (skip)\n";
			next;
		}
		
		my @P;
		if($A[1] =~ /-/){
			@P = split(/-/, $A[1]);
		}
		if($A[1] =~ /\.\./){
			@P = split(/\.\./, $A[1]);
		}
		if($P[0] && $P[1] && $P[0] =~ /\d/ && $P[0] !~ /\D/ && $P[1] =~ /\d/ && $P[1] !~ /\D/ && $P[0] < $P[1]){
			print " [$cnt] | [$A[0] ($hseqinfo->{seqID}{$prefix}{$A[0]})] : [$P[0] - $P[1]] +/- [$flsrange]\n";
			
			$P[0] -= $flsrange;
			$P[1] += $flsrange;
			
			if($P[0] < 1){
				$P[0] = 1;
			}
			elsif($P[1] > $hseq->{$A[0]}{len}){
				$P[1] = $hseq->{$A[0]}{len};
			}
			
			my $rf_eachsv = $line;
			$rf_eachsv =~ s/\:/__/;
			$rf_eachsv =~ s/\.\./-/;
			my $rf_prefix = $rf_eachsv;
			$rf_eachsv = "_cand_".$rf_eachsv.".tsv";
			
			my @tmp;
			push(@tmp, $A[0]);
			push(@tmp, $hseqinfo->{seqID}{$prefix}{$A[0]});
			push(@tmp, $P[0]);
			push(@tmp, $P[1]);
			push(@tmp, $line);
			push(@tmp, $rf_eachsv);
			push(@tmp, $rf_prefix);
			push(@{$AoSV}, \@tmp);
			$cnt++;
		}
	}
}
close $fh;

print " -> [$cnt] target SVs\n";

return $AoSV;
}


#---------------------------------------------------------------------
sub Read_seqinfo{
my $file = shift;

print "! reading seq ID alias info [$file]...\n";
open(my $fh, "<", $file);
my $hash = {};
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	if(! $line || $line =~ /\#/){
		next;
	}
	
	# example of chrinfo (tsv)
	#	prefix		convert_ID	original_ID		alias_prefix		norder
	#	Gmax_189	chr01		Gm01			Williams82_189		10
	#	Gmax_189	chr02		Gm02			Williams82_189		10
	#	Gmax_189	chr03		Gm03			Williams82_189		10
	
	my @A = split(/\t/, $line);
	my @B = split(/,/, $A[2]);
	$hash->{seqID}{$A[0]}{$A[2]} = $A[1];
	$hash->{seqID}{$A[0]}{$B[0]} = $A[1];
	
	if(defined $A[3] && ! $hash->{alias_name}{$A[0]} && $A[3] ne '-' && $A[3] ne 'NA' && $A[3] ne 'na' && $A[3] ne '0'){
		$hash->{alias_name}{$A[0]} = $A[3];
	}
	if(defined $A[4] && ! $hash->{norder}{$A[0]} && $A[4] ne '-' && $A[4] ne 'NA' && $A[4] ne 'na' && $A[4] ne '0'){
		$hash->{norder}{$A[0]} = $A[4];
		$hash->{norder_status} = 1;
	}
#	print "$A[0] $B[0] $A[1]\n";
	$cnt++;
}
close $fh;

print " -> [$cnt] lines\n";

return $hash;
}


#---------------------------------------------------------------------
sub Prep_pseudoGFF4SV{
my ($file, $hdbseq) = @_;

open(my $fh, "<", $file) or die;
my $rl = "##gff-version 3\n";
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line || $line =~ /\#/){
		next;
	}
	
	my @A = split(/\:/, $line);
	if(defined $A[0] && $A[1]){
		my @P;
		if($A[1] =~ /-/){
			@P = split(/-/, $A[1]);
		}
		if($A[1] =~ /\.\./){
			@P = split(/\.\./, $A[1]);
		}
		if($P[0] && $P[1] && $P[0] =~ /\d/ && $P[0] !~ /\D/ && $P[1] =~ /\d/ && $P[1] !~ /\D/){
			$rl .= $A[0]."\tuser\tSV\t".$P[0]."\t".$P[1]."\t.\t+\t.\tID=".$svid."\n";
			$cnt++;
		}
	}
}
close $fh;

}


#---------------------------------------------------------------------
sub Inspect_seqname{
my ($file, $attach_prefix, $qprefix, $spdir, $chrmark, $t) = @_;

print " thread [$t] | reading [$file]...\n";

my $ID = "";
my $seq = "";
my $fh;
my $nprefix = $file;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
	$nprefix =~ s/\.gz//;
}
else{
	open($fh, "<", $file) or die;
}

$nprefix =~ s/\.fasta//;
$nprefix =~ s/\.fa//;

my $cnt = 0;
my $by = 80;
my $nrpref = {};
my $tsvlist = "";
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		unless($cnt == 0){
			my $rfile = $file;
			if($rfile =~ /\.fasta/){
				$rfile =~ s/\.fasta//;
			}
			elsif($rfile =~ /\.fa/){
				$rfile =~ s/\.fa//;
			}
			
			if($ID =~ /\s/){
				my @tmp = split(/\s/, $ID);
				$ID = $tmp[0];
			}
			if($ID =~ /_/){
				my @tmp = split(/_/, $ID);
				$nrpref->{$tmp[0]} = 1;
			}
			
			$rfile = $ID.".fasta";
			if($attach_prefix =~ /y/i){
				$rfile = "$spdir/".$ID."__".$qprefix.".fasta";
			}
			
			my $len = length($seq);
			my $d = $len / $by;
			my $nseq = "";
			for(my $i = 0; $i < $d; $i++){
				my $p0 = $i * $by;
				if(($p0 + $by) < $len){
					$nseq .= substr($seq, $p0, $by)."\n";
				}
				else{
					$nseq .= substr($seq, $p0)."\n";
				}
			}
			
#			my $each_fasta = ">".$ID."\n".$nseq;
#			open(my $rfh, ">", $rfile) or die;
#			print $rfh $each_fasta;
#			close $rfh;
			
			my $chrpref = $ID;
			if($chrmark && $chrmark ne 'null' && $ID =~ /$chrmark/i){
				my @tmp = split(/$chrmark/i, $ID);
				if(defined $tmp[1]){
					$chrpref = $chrmark.$tmp[1];
				}
			}
			elsif($ID =~ /_chr/i && $ID !~ /scaffold/){
				my @tmp = split(/_chr/i, $ID);
				if(defined $tmp[1]){
					$chrpref = "chr".$tmp[1];
				}
			}
			elsif($ID =~ /_ch/i && $ID !~ /scaffold/){
				my @tmp = split(/_ch/i, $ID);
				if(defined $tmp[1]){
					$chrpref = "ch".$tmp[1];
				}
			}
			elsif($ID =~ /chr/i && $ID !~ /scaffold/i){
				my @tmp = split(/chr/i, $ID);
				if(defined $tmp[1]){
					$chrpref = "chr".$tmp[1];
				}
			}
			elsif($ID =~ /ch/i && $ID !~ /scaffold/i){
				my @tmp = split(/ch/i, $ID);
				if(defined $tmp[1]){
					$chrpref = "ch".$tmp[1];
				}
			}
			else{
				$chrpref = "scaffold";
			}
			$tsvlist .= "$qprefix\t$chrpref\t$ID\t$qprefix\t$t\n";
			
#			print "! output [$rfile]\n";
		}
		
		$seq = "";
		$ID = $line;
		$ID =~ s/\>//;
		$cnt++;
	}
	else{
		if($line){
			$seq .= $line;
		}
	}
}
close $fh;

unless($cnt == 0){
	my $rfile = $file;
	if($rfile =~ /\.fasta/){
		$rfile =~ s/\.fasta//;
	}
	elsif($rfile =~ /\.fa/){
		$rfile =~ s/\.fa//;
	}
	
	if($ID =~ /\s/){
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
	}
	if($ID =~ /_/){
		my @tmp = split(/_/, $ID);
		$nrpref->{$tmp[0]} = 1;
	}
	
	$rfile = $ID.".fasta";
	if($attach_prefix =~ /y/i){
		$rfile = "$spdir/".$ID."__".$qprefix.".fasta";
	}
	
	my $len = length($seq);
	my $d = $len / $by;
	my $nseq = "";
	for(my $i = 0; $i < $d; $i++){
		my $p0 = $i * $by;
		if(($p0 + $by) < $len){
			$nseq .= substr($seq, $p0, $by)."\n";
		}
		else{
			$nseq .= substr($seq, $p0)."\n";
		}
	}
	
#	my $each_fasta = ">".$ID."\n".$nseq;
#	open(my $rfh, ">", $rfile) or die;
#	print $rfh $each_fasta;
#	close $rfh;
	
	my $chrpref = $ID;
	if($chrmark && $chrmark ne 'null' && $ID =~ /$chrmark/i){
		my @tmp = split(/$chrmark/i, $ID);
		if(defined $tmp[1]){
			$chrpref = $chrmark.$tmp[1];
		}
	}
	elsif($ID =~ /_chr/i && $ID !~ /scaffold/){
		my @tmp = split(/_chr/i, $ID);
		if(defined $tmp[1]){
			$chrpref = "chr".$tmp[1];
		}
	}
	elsif($ID =~ /_ch/i && $ID !~ /scaffold/){
		my @tmp = split(/_ch/i, $ID);
		if(defined $tmp[1]){
			$chrpref = "ch".$tmp[1];
		}
	}
	elsif($ID =~ /chr/i && $ID !~ /scaffold/i){
		my @tmp = split(/chr/i, $ID);
		if(defined $tmp[1]){
			$chrpref = "chr".$tmp[1];
		}
	}
	elsif($ID =~ /ch/i && $ID !~ /scaffold/i){
		my @tmp = split(/ch/i, $ID);
		if(defined $tmp[1]){
			$chrpref = "ch".$tmp[1];
		}
	}
	else{
		$chrpref = "scaffold";
	}
	$tsvlist .= "$qprefix\t$chrpref\t$ID\t$qprefix\t$t\n";
	
#	print "! output [$rfile]\n";
}

#system("rm $file");

return $tsvlist;
}


#-------------------------------------------------------------------------------
sub Check_finishedlist{
my ($fintxt, $dir) = @_;

#print "! reading [$fintxt]...\n";
open(my $fh, "<", $fintxt) or return "false";
my $judge = "false";
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	if($line eq $dir){
#		print " $line = $dir (match)\n";
		$judge = "true";
		last;
	}
	else{
#		print " $line != $dir\n";
	}
}
close $fh;

#print "! judge = [$judge]\n";

return $judge;
}


#-------------------------------------------------------------------------------
sub Sortbylength_tsv{
my $lines = shift;

if($lines){
	my @L = split(/\n/, $lines);
#	$result_all .= $prefix."\t".$ID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
	
	my $AoA = [];
	foreach my $l (@L){
		my @A = split(/\t/, $l);
		push(@{$AoA}, \@A);
	}
	@{$AoA} = sort {$b->[4] <=> $a->[4]} @{$AoA};
	
	my $fasta;
	foreach my $A (@{$AoA}){
#		$fasta .= ">".$A->[1]." status=".$A->[2]."\n".$A->[3]."\n";
		$fasta .= ">".$A->[1]."\n".$A->[3]."\n";
	}
	return $fasta;
}
else{
	return;
}

}


#-------------------------------------------------------------------------------
sub FindgeneID{
my ($qid, $dbfasta, $dbgff, $genelist, $qfasta, $outdir, $sample_prefix, $t) = @_;

my $prefix = $qfasta;
$prefix =~ s/\.fasta//;
$prefix =~ s/\.fa//;

my @DD = split(/\//, $prefix);
my $nDD = @DD;
$prefix = $DD[$nDD - 1];

if($sample_prefix eq 'null'){
	$sample_prefix = $prefix;
}

print " thread [$t] : [$sample_prefix]...\n";
my $judge = "false";
if(-e $genelist){
	open(my $fh, "<", $genelist) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		my @A = split(/,/, $line);
		if($A[0] =~ /$qid/i){
			$judge = "true";
			last;
		}
	}
	close $fh;
}

my $result_BDBH = "";
my $result_BDH = "";
my $result_all = "";
my $cnt_BDBH = 0;
my $cnt_BDH = 0;
my $cnt_all = 0;
if($judge eq 'true'){
	my $asm2sv_fasta = "./$outdir/selected_predict_orf_$prefix.fasta";
	my $asm2sv_gff = "./$outdir/selected_predict_orf_$prefix.gff";
	
	if(-e $asm2sv_fasta && -e $asm2sv_gff){
		open(my $fh1, "<", $asm2sv_gff) or die;
		my $hstatus = {};
		while(my $line = <$fh1>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			unless($line){
				next;
			}
			my @A = split(/\t/, $line);
			if($A[2] && $A[2] eq 'transcript' && $A[8]){
				my @tag = split(/\;/, $A[8]);
				my $gid;
				my $tid;
				my $status;
				foreach my $str (@tag){
					if($str =~ /ID\=/){
						$tid = $str;
						$tid =~ s/ID\=//;
					}
					elsif($str =~ /Parent\=/){
						$gid = $str;
						$gid =~ s/Parent\=//;
					}
					elsif($str =~ /status\=/){
						$status = $str;
						$status =~ s/status\=//;
					}
				}
				
				if($gid && $tid && $status && $gid =~ /$qid/i && $tid =~ /$qid/i){
					$hstatus->{$tid} = $status;
				}
			}
		}
		close $fh1;
		
		open(my $fh2, "<", $asm2sv_fasta) or die;
		my $ID = "";
		my $seq = "";
		while(my $line = <$fh2>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			unless($line){
				next;
			}
			if($line =~ /\>/){
				if($seq){
					if($ID =~ /$qid/i && $hstatus->{$ID}){
						my $len = length($seq);
						my $rID = $ID;
						my $qidr = "_".$qid;
						$rID =~ s/$prefix/$sample_prefix/;
						$rID =~ s/$qidr//;
						$result_all .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
						$cnt_all++;
						
						if($hstatus->{$ID} eq 'BDBH'){
							$result_BDBH .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
							$result_BDH .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
							$cnt_BDBH++;
							$cnt_BDH++;
						}
						elsif($hstatus->{$ID} eq 'BDH'){
							$result_BDH .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
							$cnt_BDH++;
						}
					}
				}
				
				$ID = $line;
				$ID =~ s/\>//;
				$seq = "";
			}
			else{
				$line =~ s/\.//;
				if($line){
					$seq .= $line;
				}
			}
		}
		close $fh2;
		
		if($seq){
			if($ID =~ /$qid/i && $hstatus->{$ID}){
				my $len = length($seq);
				my $rID = $ID;
				my $qidr = "_".$qid;
				$rID =~ s/$prefix/$sample_prefix/;
				$rID =~ s/$qidr//;
				$result_all .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
				$cnt_all++;
				
				if($hstatus->{$ID} eq 'BDBH'){
					$result_BDBH .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
					$result_BDH .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
					$cnt_BDBH++;
					$cnt_BDH++;
				}
				elsif($hstatus->{$ID} eq 'BDH'){
					$result_BDH .= $sample_prefix."\t".$rID."\t".$hstatus->{$ID}."\t".$seq."\t".$len."\n";
					$cnt_BDH++;
				}
			}
		}
	}
}
else{
	print " thread [$t] : [$sample_prefix] | missing query [$qid] in [$genelist]...\n";
}

my $rh = {};
if(! $result_all){
	print " thread [$t] : [$sample_prefix] | no sequence found for query [$qid]...\n";
}
else{
	if($result_BDBH){
		$rh->{tsv_BDBH} .= $result_BDBH;
		$rh->{cnt_BDBH} = $cnt_BDBH;
	}
	if($result_BDH){
		$rh->{tsv_BDH} .= $result_BDH;
		$rh->{cnt_BDH} = $cnt_BDH;
	}
	if($result_all){
		$rh->{tsv_all} .= $result_all;
		$rh->{cnt_all} = $cnt_all;
	}
}

return $rh;
}


#-------------------------------------------------------------------------------
sub FixGff{
my $file = shift;

unless(-e $file){
	return;
}

my $backup = "_original_".$file;
unless(-e $backup){
	system("cp $file $backup");
}

print "! fix and sorting [$file]...\n";
open(my $fh, "<", $file) or die;
my $AoG1 = [];
my $AoG2 = [];
my $gh = {};
my $th = {};
my $t2g = {};
my $g2t = {};
my $cnt_gid = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	elsif($line =~ /\#/){
		next;
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	my $tid;
	my $gid;
	
	if($A[2] eq 'gene'){
		foreach my $val (@tag){
			if($val =~ /ID\=/ && $val !~ /Alt/i){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		
		my @tmp;
		push(@tmp, $gid);
		push(@tmp, $A[0]);
		push(@tmp, $A[3]);
		
		if($A[0] !~ /scaffold/i && $A[0] !~ /mithoch/i && $A[0] !~ /chloro/i){
			push(@{$AoG1}, \@tmp);
		}
		else{
			push(@{$AoG2}, \@tmp);
		}
		
		$gh->{$gid}{pos0} = $A[3];
		$gh->{$gid}{pos1} = $A[4];
		$gh->{$gid}{method} = $A[1];
		$gh->{$gid}{numTID} = 0;
		
		$A[1] = "Asm2sv";
		$gh->{$gid}{header} = join("\t", @A)."\n";
		$cnt_gid++;
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA'){
		foreach my $val (@tag){
			if($val =~ /ID\=/ && $val !~ /Alt/i){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/ && $val !~ /Alt/i){
				$gid = $val;
				$gid =~ s/Parent\=//;
			}
		}
		
		if($gid =~ /_gthTarget=mRNA/){
			my @tmp = split(/_gthTarget=mRNA/, $gid);
			$gid = $tmp[0]."_gth";
			$A[8] = "ID=".$tid."\;Parent=".$gid;
		}
		
		$g2t->{$gid} .= $tid."\n";
		$gh->{$gid}{numTID} += 1;
		$th->{$tid}{pos0} = $A[3];
		$th->{$tid}{pos1} = $A[4];
		
		$A[1] = "Asm2sv";
		$th->{$tid}{header} = join("\t", @A)."\n";
		$t2g->{$tid} = $gid;
	}
	elsif($A[2] eq 'CDS'){
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		
		$th->{$tid}{CDS} .= join("\t", @A)."\n";
	}
	else{
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
				last;
			}
		}
		
		$th->{$tid}{other} .= join("\t", @A)."\n";
	}
}
close $fh;

#print "! [$cnt_gid] gene ID found in [$file]\n";

@{$AoG1} = sort {$a->[2] <=> $b->[2]} @{$AoG1};
@{$AoG1} = sort {$a->[1] cmp $b->[1]} @{$AoG1};
@{$AoG2} = sort {$a->[2] <=> $b->[2]} @{$AoG2};
@{$AoG2} = sort {$a->[1] cmp $b->[1]} @{$AoG2};

my $rgff = "##gff-version 3\n";
foreach my $tmp (@{$AoG1}){
	my $gid = $tmp->[0];
	my $method = $gh->{$gid}{method};
	
	unless($g2t->{$gid}){
		next;
	}
	
	my @TID = split(/\n/, $g2t->{$gid});
	my $each_rgff;
	foreach my $tid (@TID){
		if($method =~ /gth/){
			my $dline = $th->{$tid}{CDS};
			if($th->{$tid}{other}){
				$dline .= $th->{$tid}{other};
			}
			
			my @L = split(/\n/, $dline);
			my $AoL = [];
			foreach my $line (@L){
				my @A = split(/\t/, $line);
				push(@{$AoL}, \@A);
			}
			@{$AoL} = sort{$a->[3] <=> $b->[3]} @{$AoL};
			
			$dline = "";
			foreach my $A (@{$AoL}){
				$A->[1] = "Asm2sv";
				$dline .= join("\t", @{$A})."\n";
			}
			$each_rgff .= $th->{$tid}{header}.$dline;
		}
		elsif($method =~ /miniprot/){
			my $dline = $th->{$tid}{CDS};
			if($th->{$tid}{other}){
				$dline .= $th->{$tid}{other};
			}
			
			my @L = split(/\n/, $dline);
			my $AoL = [];
			foreach my $line (@L){
				my @A = split(/\t/, $line);
				
				if($A[2] eq 'CDS'){
					my @B = @A;
					$B[2] = "exon";
					my @tag = split(/\;/, $B[8]);
					$tag[0] =~ s/\.CDS/\.exon/;
					$B[8] = join("\;", @tag);
					push(@{$AoL}, \@B);
				}
				elsif($A[2] eq 'exon'){
					next;
				}
				push(@{$AoL}, \@A);
			}
			@{$AoL} = sort{$a->[3] <=> $b->[3]} @{$AoL};
			
			$dline = "";
			foreach my $A (@{$AoL}){
				$A->[1] = "Asm2sv";
				$dline .= join("\t", @{$A})."\n";
			}
			$each_rgff .= $th->{$tid}{header}.$dline;
		}
	}
	
	if($each_rgff){
		$rgff .= $gh->{$gid}{header};
		$rgff .= $each_rgff;
	}
}
foreach my $tmp (@{$AoG2}){
	my $gid = $tmp->[0];
	my $method = $gh->{$gid}{method};
	
	unless($g2t->{$gid}){
		next;
	}
	
	my @TID = split(/\n/, $g2t->{$gid});
	my $each_rgff;
	foreach my $tid (@TID){
		if($method =~ /gth/){
			my $dline = $th->{$tid}{CDS};
			if($th->{$tid}{other}){
				$dline .= $th->{$tid}{other};
			}
			
			my @L = split(/\n/, $dline);
			my $AoL = [];
			foreach my $line (@L){
				my @A = split(/\t/, $line);
				push(@{$AoL}, \@A);
			}
			@{$AoL} = sort{$a->[3] <=> $b->[3]} @{$AoL};
			
			$dline = "";
			foreach my $A (@{$AoL}){
				$A->[1] = "Asm2sv";
				$dline .= join("\t", @{$A})."\n";
			}
			$each_rgff .= $th->{$tid}{header}.$dline;
		}
		elsif($method =~ /miniprot/){
			my $dline = $th->{$tid}{CDS};
			if($th->{$tid}{other}){
				$dline .= $th->{$tid}{other};
			}
			
			my @L = split(/\n/, $dline);
			my $AoL = [];
			foreach my $line (@L){
				my @A = split(/\t/, $line);
				
				if($A[2] eq 'CDS'){
					my @B = @A;
					$B[2] = "exon";
					my @tag = split(/\;/, $B[8]);
					$tag[0] =~ s/\.CDS/\.exon/;
					$B[8] = join("\;", @tag);
					push(@{$AoL}, \@B);
				}
				elsif($A[2] eq 'exon'){
					next;
				}
				push(@{$AoL}, \@A);
			}
			@{$AoL} = sort{$a->[3] <=> $b->[3]} @{$AoL};
			
			$dline = "";
			foreach my $A (@{$AoL}){
				$A->[1] = "Asm2sv";
				$dline .= join("\t", @{$A})."\n";
			}
			$each_rgff .= $th->{$tid}{header}.$dline;
		}
	}
	
	if($each_rgff){
		$rgff .= $gh->{$gid}{header};
		$rgff .= $each_rgff;
	}
}

if($rgff){
	open(my $rfh, ">", $file);
	print $rfh $rgff;
	close $rfh;
	print "! revised [$file]\n";
}

}


#-------------------------------------------------------------------------------
sub CheckORFsearch_prevresult{
my $file = shift;

open(my $fh, "<", $file);
my $judge = "false";
my $cnt = 0;
my $cnt_na = 0;
my $cnt_pr = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($cnt > 0){
		my @A = split(/\t/, $line);
		my $numA = @A;
		if(! $A[34]){
			$judge = "false";
			last;
		}
		elsif($A[34] eq '-' || $A[34] eq 'null'){
			$cnt_na++;
		}
		elsif($A[34] =~ /[0-9]/){
			$cnt_pr++;
		}
	}
	$cnt++;
}
close $fh;

#if($cnt_pr > int($cnt / 4) ){
if($cnt_pr > 0){
	$judge = "true";
}

return $judge;
}


#-------------------------------------------------------------------------------
sub ResetORFresult{
my $file = shift;

open(my $fh, "<", $file);
my $nlines = "";
my $cnt = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($cnt == 0){
		$nlines .= $line."\n";
	}
	else{
		my @A = split(/\t/, $line);
		my $numA = @A;
		if($numA > 35){
			for(my $i = 34; $i < 39; $i++){
				$A[$i] = "-";
			}
		}
		$nlines .= join("\t", @A)."\n";
	}
	$cnt++;
}
close $fh;

open(my $rfh, ">", $file);
print $rfh $nlines;
close $rfh;

}


#-------------------------------------------------------------------------------
sub Read_datalist_forvcf{
my $file = shift;
my $datapath = shift;
my $option = shift;
my $hbasesamples = shift;
my $gid_alias = shift;

if(! $gid_alias || ! -e $gid_alias){
	$gid_alias = "null";
}

print "! reading data list [$file]...\n";
open(my $fh, "<", $file);
my @VF;
my $VF_str;
my @H;
my $cnt = 0;
my $err = 0;
my $nrfasta = {};
my $nrgff = {};
my $setref = "null";
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if(! $line || $line =~ /\#/){
		next;
	}
	else{
		my @A = split(/,/, $line);
		my $numA = @A;
		
		if($numA > 8){
			$numA = 8;
		}
		elsif($numA < 8){
			print "! expect column = 8 but only [$numA]...\n";
			$err++;
		}
		
		if($line =~ /dbfasta/ && $line =~ /qfasta/){
			# dbfasta	dbgff	genelist	qfasta	qgff	qpsl	outdir	custom_prefix
			
			for(my $i = 0; $i < $numA; $i++){
				push(@H, $A[$i]);
			}
			next;
		}
		else{
			my $missing = 0;
			for(my $i = 0; $i < $numA; $i++){
				if($H[$i] eq 'qpsl' || $H[$i] eq 'qgff' || $H[$i] eq 'chralias' || $H[$i] eq 'prev_result'){
					if(! $A[$i] || ! -e $A[$i]){
						$A[$i] = "null";
					}
				}
				elsif($H[$i] eq 'outdir'){
					if(! $A[$i] || $A[$i] eq '-' || $A[$i] eq 'NA' || $A[$i] eq 'na' || $A[$i] eq 'N/A' || $A[$i] eq 'n.a.'){
						$A[$i] = "null";
					}
				}
				elsif($H[$i] eq 'sample_prefix' || $H[$i] eq 'custom_prefix'){
					if(! $A[$i] || $A[$i] eq '-' || $A[$i] eq 'NA' || $A[$i] eq 'na' || $A[$i] eq 'N/A' || $A[$i] eq 'n.a.'){
						$A[$i] = "null";
					}
				}
				else{
					if($datapath eq 'null'){
						if(! -e $A[$i]){
							print " [$cnt] : missing [$A[$i]]\n";
							$missing++;
						}
					}
					else{
						if(! -e "$datapath/$A[$i]"){
							print " [$cnt] : missing [$datapath/$A[$i]]\n";
							$missing++;
						}
					}
				}
			}
			if($missing == 0){
				my $hash = {};
				for(my $i = 0; $i < $numA; $i++){
					$hash->{$H[$i]} = $A[$i];
				}
				
				my @tmp0 = split(/\//, $hash->{dbfasta});
				my $ntmp0 = @tmp0;
				my $dbpref = $tmp0[$ntmp0 - 1];
				$dbpref =~ s/\.fasta//;
				$dbpref =~ s/\.fa//;
				$hash->{dbpref} = $dbpref;
				
#				$nrfasta->{$tmp0[$ntmp0 - 1]} = 1;
				$nrfasta->{$dbpref} = 1;
				
				my @tmp1 = split(/\//, $hash->{qfasta});
				my $ntmp1 = @tmp1;
				my $qpref = $tmp1[$ntmp1 - 1];
				$qpref =~ s/\.fasta//;
				$qpref =~ s/\.fa//;
				$hash->{qpref} = $qpref;
				
				my @tmp2 = split(/\//, $hash->{dbgff});
				my $ntmp2 = @tmp2;
				my $dbgff = $tmp2[$ntmp2 - 1];
				
#				$nrgff->{$tmp2[$ntmp2 - 1]} = 1;
				$nrgff->{$dbgff} = 1;
				
				my @tmp3 = split(/\//, $hash->{qgff});
				my $ntmp3 = @tmp3;
				my $qgff = $tmp3[$ntmp3 - 1];
				
				if(! $hash->{custom_prefix}){
					$hash->{custom_prefix} = $qpref;
				}
#				my $custom_prefix = $hash->{custom_prefix};
#				if(! $hbasesamples->{$custom_prefix}){
#					print " [$hash->{custom_prefix}] : skip as missing in base VCF\n";
#					next;
#				}
				$cnt++;
				
				if($hash->{outdir} eq 'null'){
					$hash->{outdir} = "result_asm2sv_".$dbpref."_vs_".$qpref;			# do not change this
				}
				
				if($option eq 'check'){
					if($datapath eq 'null'){
						$hash->{geneSV} = $hash->{outdir}."/rev2sv/genebased_asm2sv_".$hash->{custom_prefix}.".vcf";
						$setref = $hash->{dbfasta};
						
						if(! -e $hash->{geneSV}){
							$hash->{geneSV} = $hash->{outdir}."/rev2sv/genebased_asm2sv_".$qpref.".vcf";
						}
					}
					else{
						$hash->{geneSV} = $datapath."/".$hash->{outdir}."/rev2sv/genebased_asm2sv_".$hash->{custom_prefix}.".vcf";
						$setref = $datapath."/".$hash->{dbfasta};
						
						if(! -e $hash->{geneSV}){
							$hash->{geneSV} = $datapath."/".$hash->{outdir}."/rev2sv/genebased_asm2sv_".$qpref.".vcf";
						}
					}
					
					if(-e $hash->{geneSV}){
						print " [$hash->{custom_prefix}] : v=[$hash->{geneSV}] <OK>\n";
						push(@VF, $hash->{geneSV});
						$VF_str .= "$hash->{custom_prefix}\t$hash->{geneSV}\n";
					}
					else{
						print " [$hash->{custom_prefix}] : missing [$hash->{geneSV}]...\n";
						$err = 1;
					}
				}
			}
			else{
				$err = 1;
			}
		}
	}
}
close $fh;

my @NRF = keys(%{$nrfasta});
my @NRG = keys(%{$nrgff});
my $num_NRF = @NRF;
my $num_NRG = @NRG;
my $unique_reffasta = "";
my $unique_refgff = "";

if($num_NRF == 1 && $num_NRG == 1){
	print "! dbfasta and dbgff are unique : [$NRF[0]] [$NRG[0]] <OK>\n";
	$unique_reffasta = $NRF[0];
	$unique_refgff = $NRG[0];
}
elsif($err == 0){
	print "\n! error : duplicated dbfasta and/or dbgff entries...\n";
	print "  - [$num_NRF] dbfasta : @NRF\n";
	print "  - [$num_NRG] dbgff : @NRG\n";
	$err = 1;
}
if($err == 0){
	print "! [$cnt] samples selected\n";
}

return (\@VF, $VF_str, $err, $setref);
}


#-------------------------------------------------------------------------------
sub Read_datalist{
my $file = shift;
my $option = shift;
my $gid_alias = shift;

if(! $gid_alias || ! -e $gid_alias){
	$gid_alias = "null";
}

print "! reading data list [$file]...\n";
open(my $fh, "<", $file);
my $AoA = [];
my @H;
my $cnt = 0;
my $err = 0;
my $nrfasta = {};
my $nrgff = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if(! $line || $line =~ /\#/){
		next;
	}
	else{
		my @A = split(/,/, $line);
		my $numA = @A;
		
		if($numA > 8){
			$numA = 8;
		}
		elsif($numA < 8){
			print "! expect column = 8 but only [$numA]...\n";
			$err++;
		}
		
		if($line =~ /dbfasta/ && $line =~ /qfasta/){
			# dbfasta	dbgff	genelist	qfasta	qgff	qpsl	outdir	custom_prefix
			
			for(my $i = 0; $i < $numA; $i++){
				push(@H, $A[$i]);
			}
			next;
		}
		else{
			$cnt++;
			my $missing = 0;
			for(my $i = 0; $i < $numA; $i++){
				if($H[$i] eq 'qpsl' || $H[$i] eq 'qgff' || $H[$i] eq 'chralias' || $H[$i] eq 'prev_result'){
					if(! $A[$i] || ! -e $A[$i]){
						$A[$i] = "null";
					}
				}
				elsif($H[$i] eq 'outdir'){
					if(! $A[$i] || $A[$i] eq '-' || $A[$i] eq 'NA' || $A[$i] eq 'na' || $A[$i] eq 'N/A' || $A[$i] eq 'n.a.'){
						$A[$i] = "null";
					}
				}
				elsif($H[$i] eq 'sample_prefix' || $H[$i] eq 'custom_prefix'){
					if(! $A[$i] || $A[$i] eq '-' || $A[$i] eq 'NA' || $A[$i] eq 'na' || $A[$i] eq 'N/A' || $A[$i] eq 'n.a.'){
						$A[$i] = "null";
					}
				}
				else{
					if(! -e $A[$i]){
						print " [$cnt] : missing [$A[$i]]\n";
						$missing++;
					}
				}
			}
			if($missing == 0){
				my $hash = {};
				for(my $i = 0; $i < $numA; $i++){
					$hash->{$H[$i]} = $A[$i];
				}
				
				my @tmp0 = split(/\//, $hash->{dbfasta});
				my $ntmp0 = @tmp0;
				my $dbpref = $tmp0[$ntmp0 - 1];
				$dbpref =~ s/\.fasta//;
				$dbpref =~ s/\.fa//;
				$hash->{dbpref} = $dbpref;
				
#				$nrfasta->{$tmp0[$ntmp0 - 1]} = 1;
				$nrfasta->{$dbpref} = 1;
				
				my @tmp1 = split(/\//, $hash->{qfasta});
				my $ntmp1 = @tmp1;
				my $qpref = $tmp1[$ntmp1 - 1];
				$qpref =~ s/\.fasta//;
				$qpref =~ s/\.fa//;
				$hash->{qpref} = $qpref;
				
				my @tmp2 = split(/\//, $hash->{dbgff});
				my $ntmp2 = @tmp2;
				my $dbgff = $tmp2[$ntmp2 - 1];
				
#				$nrgff->{$tmp2[$ntmp2 - 1]} = 1;
				$nrgff->{$dbgff} = 1;
				
				my @tmp3 = split(/\//, $hash->{qgff});
				my $ntmp3 = @tmp3;
				my $qgff = $tmp3[$ntmp3 - 1];
				
				my $expected_psl_name = "lastal_q-".$qpref."_DB-".$dbpref;
				if(! $hash->{outdir}){
					$hash->{outdir} = "result_asm2sv_".$dbpref."_vs_".$qpref;
				}
				my $expected_svresult = "./$hash->{outdir}/rev_summary_asm2sv_".$qpref.".tsv";
				my $expected_svresult_alias = "./$hash->{outdir}/rev_summary_asm2sv_".$qpref."_aliasID.tsv";
				my $expected_prefictorf = "./$hash->{outdir}/selected_predict_orf_".$qpref.".fasta";
				
				if($option eq 'makecmd' || $option eq 'inspect-SV'){
					if($hash->{qpsl} && $hash->{qpsl} ne 'null' && -e $hash->{qpsl}){
						if($hash->{qpsl} !~ /$expected_psl_name/){
							print "! specified file [$hash->{qpsl}] does not match the expected file name [$expected_psl_name], skip...\n";
							$hash->{qpsl} = "null";
						}
						
						if($hash->{qgff} && $hash->{qgff} ne 'null' && -e $hash->{qgff}){
							print " [$cnt] : db=[$hash->{dbfasta}] q=[$hash->{qfasta} + $hash->{qgff}] psl=[$hash->{qpsl}] <OK>\n";
						}
						else{
							print " [$cnt] : db=[$hash->{dbfasta}] q=[$hash->{qfasta}] psl=[$hash->{qpsl}] <OK>\n";
						}
						push(@{$AoA}, $hash);
					}
					elsif($hash->{qpsl} && $hash->{qpsl} ne 'null' && ! -e $hash->{qpsl}){
						print " [$cnt] : db=[$hash->{dbfasta}] q=[$hash->{qfasta}] | psl=[$hash->{qpsl}] <not found> skip...\n";
					}
					else{
						if($hash->{qgff} && $hash->{qgff} ne 'null' && -e $hash->{qgff}){
							print " [$cnt] : db=[$hash->{dbfasta}] q=[$hash->{qfasta} + $hash->{qgff}] <OK>\n";
						}
						else{
							print " [$cnt] : db=[$hash->{dbfasta}] q=[$hash->{qfasta}] <OK>\n";
						}
						push(@{$AoA}, $hash);
					}
				}
				elsif($option eq 'unite' || $option eq 'updateref' || $option eq 'findgene'){
					if($option eq 'unite' && $gid_alias && -e $expected_svresult_alias){
						$expected_svresult = $expected_svresult_alias;
					}
					
					if(-e $expected_svresult){
						if($dbpref eq $qpref){
							if($option eq 'unite'){
								print " [$cnt] : sv result=[$expected_svresult] <OK> *reference\n";
							}
							$hash->{refgenome} = $dbpref;
							$hash->{reffasta} = $hash->{dbfasta};
							$hash->{refgff} = $hash->{dbgff};
						}
						elsif($option eq 'unite'){
							print " [$cnt] : sv result=[$expected_svresult] <OK>\n";
						}
						$hash->{svresult} = $expected_svresult;
						$hash->{predictorf} = $expected_prefictorf;
						push(@{$AoA}, $hash);
					}
					else{
						print " [$cnt] : missing [$expected_svresult]...\n";
					}
				}
			}
			else{
				$err = 1;
			}
		}
	}
}
close $fh;

my @NRF = keys(%{$nrfasta});
my @NRG = keys(%{$nrgff});
my $num_NRF = @NRF;
my $num_NRG = @NRG;
my $unique_reffasta = "";
my $unique_refgff = "";

if($num_NRF == 1 && $num_NRG == 1){
	print "! dbfasta and dbgff are unique : [$NRF[0]] [$NRG[0]] <OK>\n";
	$unique_reffasta = $NRF[0];
	$unique_refgff = $NRG[0];
}
elsif($err == 0){
	print "\n! error : duplicated dbfasta and/or dbgff entries...\n";
	print "  - [$num_NRF] dbfasta : @NRF\n";
	print "  - [$num_NRG] dbgff : @NRG\n";
	$err = 1;
}
if($err == 0){
	print "! total [$cnt] samples\n";
}

if($option eq 'updateref'){
	return ($AoA, $err, $unique_reffasta, $unique_refgff);
}
else{
	return ($AoA, $err);
}

}


#-------------------------------------------------------------------------------
sub Batch_plot{
my $shfile = shift;
my $t = shift;
my $qgene = shift;
my $qfasta = shift;
my $mpolicy = shift;
my $tmplist = shift;
my $logfile = shift;
my $each_cpu = shift;

if($mpolicy eq 'fasta'){
	print " thread [$t] : [$qfasta]\n";
}
elsif($mpolicy eq 'gene'){
	print " thread [$t] : [$qgene]\n";
}
if(system("bash $shfile >> $logfile 2>&1") != 0){
	print "! thread [$t] : failed\n";
}
#else{
#	print "! thread [$t] : finished\n";
#}
if(-e $tmplist){
	system("rm $tmplist");
}

}


#-------------------------------------------------------------------------------
sub ConvertGID_final_summary{
my ($rfile_final, $gid_alias) = @_;

print " - [$gid_alias] is specified as gene ID alias\n";
my $halias = {};
if(-e $gid_alias){
	open(my $fh, "<", $gid_alias);
	my $icns = -1;
	my $iori = -1;
	my $cnt_skip = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		unless($line){
			next;
		}
		my @A = split(/,/, $line);
		my $numA = @A;
		if($line =~ /qID_consensus/ && $line =~ /qID_original/){
			for(my $i = 0; $i < $numA; $i++){
				if($A[$i] eq 'qID_consensus'){
					$icns = $i;
				}
				elsif($A[$i] eq 'qID_original'){
					$iori = $i;
				}
			}
		}
		else{
			if($icns < 0 || ! $A[$icns]){
				print " - missing column for 'qID_consensus', skip...\n";
				return;
			}
			if($iori < 0 || ! $A[$iori]){
				print " - missing column for 'qID_original', skip...\n";
				return;
			}
			if(! $A[$icns] || $A[$icns] eq '-' || $A[$icns] eq 'NA' || $A[$icns] eq 'na' || $A[$icns] eq 'N/A'){
				$A[$icns] = $A[$iori];
			}
			if(! $halias->{$A[$icns]}){
				$halias->{$A[$icns]} = $A[$iori];		# convert qID_consensus to qID_original
			}
			if($A[$iori] && $A[$iori] =~ /GlymaJER/ && $A[0] =~ /GlymaJER/ && $A[0] ne $A[$iori]){
#				print " $A[0] -> $A[$iori]\n";
				$halias->{$A[0]} = $A[$iori];			# convert "old qID_original (A[0])" to qID_original
			}
		}
	}
	close $fh;
}

if(-e $rfile_final){
	open(my $fh, "<", $rfile_final);
	my $rev = "";
	my $cnt_rep = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		unless($line){
			next;
		}
		my @A = split(/\t/, $line);
		my $numA = @A;
		if($line =~ /directory/ && $line =~ /dbfasta/){
			$rev .= $line."\n";
		}
		else{
			if($halias->{$A[23]} && $halias->{$A[23]} ne '-'){
				$A[23] = $halias->{$A[23]};
				$cnt_rep++;
			}
			$rev .= join("\t", @A)."\n";
		}
	}
	close $fh;
	
	print " - [$cnt_rep] gene ID replaced\n";
	$rfile_final =~ s/\.tsv//;
	$rfile_final .= "_aliasID.tsv";
	open(my $rfh, ">", $rfile_final);
	print $rfh $rev;
	close $rfh;
	print "! output [$rfile_final]\n";
}

}


#-------------------------------------------------------------------------------
sub Summarize_result{
my $hash = shift;
my $genelist = shift;
my $dbpref = shift;
my $qpref = shift;
my $g2tdb = shift;
my $rfile_final = shift;
my $log_final = shift;
my $neighbor_tlen = shift;
my $skip_orfsearch = shift;
my $rorf_final = shift;
my $rgff_final = shift;

my $hentry = {};
my $log_stat = "";
if(-e $genelist){
	print "\n! reading entry list [$genelist]...\n";
	open(my $fh, "<", $genelist);
	my $cnt = 0;
	my $cnt_present1 = 0;
	my $cnt_present2 = 0;
	my $cnt_present3 = 0;
	my $cnt_absent1 = 0;
	my $cnt_absent2 = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		
		my @A = split(/,/, $line);
		unless($g2tdb->{$A[0]}){
			next;
		}
		$hentry->{$A[0]} = 1;
		
		if(! $hash->{$A[0]}{P} && ! $hash->{$A[0]}{P0} && ! $hash->{$A[0]}{P1} && ! $hash->{$A[0]}{P2} && ! $hash->{$A[0]}{P3} && ! $hash->{$A[0]}{A}){
#			print "$line\n";
			$hash->{$A[0]}{A} = "$qpref\t$dbpref\t$A[1]\t-\t-\t$A[2]\t$A[3]\t$qpref\tno hit or not target\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t$A[0]\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-";
			$hash->{$A[0]}{i} = "-";
			$cnt_absent1++;
		}
		elsif($hash->{$A[0]}{P}){
			$cnt_present1++;
		}
		elsif($hash->{$A[0]}{P0}){
			$cnt_present2++;
		}
		elsif($hash->{$A[0]}{P1}){
			$cnt_present3++;
		}
		elsif($hash->{$A[0]}{P2}){
			$cnt_present2++;
		}
		elsif($hash->{$A[0]}{P3}){
			$cnt_present3++;
		}
		elsif($hash->{$A[0]}{A}){
			$cnt_absent2++;
		}
		$cnt++;
	}
	close $fh;
	
	if($skip_orfsearch){
		print "! total [$cnt] entries\n";
		print " - [$cnt_present1] = confirmed alignment\n";
#		print " - [$cnt_present2] = confirmed alignment but missing ORF\n";
		print " - [$cnt_present3] = confirmed alignment partly\n";
		print " - [$cnt_absent2] = missing alignment\n";
		print " - [$cnt_absent1] = missing entry\n";
		
		$log_stat .= "gene_list\t$genelist\n";
		$log_stat .= "confirmed alignment\t$cnt_present1\n";
#		$log_stat .= "confirmed alignment but missing ORF\t$cnt_present2\n";
		$log_stat .= "confirmed alignment partly\t$cnt_present3\n";
		$log_stat .= "missing alignment\t$cnt_absent2\n";
		$log_stat .= "missing entry\t$cnt_absent1\n";
	}
	else{
		print "! total [$cnt] entries\n";
		print " - [$cnt_present1] = confirmed both alignment and ORF\n";
		print " - [$cnt_present2] = confirmed alignment but missing ORF\n";
		print " - [$cnt_present3] = confirmed alignment partly\n";
		print " - [$cnt_absent2] = missing alignment\n";
		print " - [$cnt_absent1] = missing entry\n";
		
		$log_stat .= "gene_list\t$genelist\n";
		$log_stat .= "confirmed both alignment and ORF\t$cnt_present1\n";
		$log_stat .= "confirmed alignment but missing ORF\t$cnt_present2\n";
		$log_stat .= "confirmed alignment partly\t$cnt_present3\n";
		$log_stat .= "missing alignment\t$cnt_absent2\n";
		$log_stat .= "missing entry\t$cnt_absent1\n";
	}
}

my @GID = keys(%{$hash});
my $AoA = [];
my $orf_fasta = "";
my $orf_gff = "";
my $nrseq = {};
foreach my $gid (@GID){
	if(! $hentry->{$gid}){
		next;
	}
	
	my @A;
	if($hash->{$gid}{P}){
		@A = split(/\t/, $hash->{$gid}{P});
#		$hash->{$gid}{i} .= " P";
		push(@A, $hash->{$gid}{i});
	}
	elsif($hash->{$gid}{P0}){
		@A = split(/\t/, $hash->{$gid}{P0});
#		$hash->{$gid}{i} .= " P0";
		push(@A, $hash->{$gid}{i});
		$A[22] .= " but missing ORF";
	}
	elsif($hash->{$gid}{P1}){
		@A = split(/\t/, $hash->{$gid}{P1});
#		$hash->{$gid}{i} .= " P1";
		push(@A, $hash->{$gid}{i});
	}
	elsif($hash->{$gid}{P2}){
		@A = split(/\t/, $hash->{$gid}{P2});
#		$hash->{$gid}{i} .= " P2";
		push(@A, $hash->{$gid}{i});
		$A[22] .= " but missing ORF";
	}
	elsif($hash->{$gid}{P3}){
		@A = split(/\t/, $hash->{$gid}{P3});
#		$hash->{$gid}{i} .= " P3";
		push(@A, $hash->{$gid}{i});
	}
	elsif($hash->{$gid}{A}){
		@A = split(/\t/, $hash->{$gid}{A});
		push(@A, $hash->{$gid}{i});
	}
	push(@{$AoA}, \@A);
	
	if($hash->{$gid}{orf}){
		my $each_orf_fasta = $hash->{$gid}{orf};
		
		unless($nrseq->{seq}{$gid}){
			$orf_fasta .= $hash->{$gid}{orf};
			$nrseq->{seq}{$gid} = 1;
		}
	}
	if($hash->{$gid}{pgff}){
		my $each_orf_gff = $hash->{$gid}{pgff};
		
		unless($nrseq->{gff}{$gid}){
			$orf_gff .= $hash->{$gid}{pgff};
			$nrseq->{gff}{$gid} = 1;
		}
	}
#	else{
#		print "! missing orf for [$gid]...\n";
#		sleep(1);
#	}
}

@{$AoA} = sort {$a->[5] <=> $b->[5]} @{$AoA};
@{$AoA} = sort {$a->[2] cmp $b->[2]} @{$AoA};

my $header_summary = "directory\tdbfasta\tseqid\tpos0\tpos1\tsp0\tsp1\tqfasta\tqfasta seqid\thit pos0\thit pos1\tgroup\thit sp0\thit sp1\tbp (sp0-sp1)\tbp hit-align (sp0-sp1)\tbp hit-span (sp0-sp1)\tbp hit-span woN (sp0-sp1)\tbp insertion\talign ratio (1=not disrupted)\tinsert ratio (1=not disrupted)\tseq normality (1=not disrupted)\tjudge\tgene_id\t";
$header_summary .= "5'-promoter bp hit ($neighbor_tlen bp)\t5'-promoter align ratio ($neighbor_tlen bp)\t3'-UTR bp hit ($neighbor_tlen bp)\t3'-UTR align ratio ($neighbor_tlen bp)\t";
$header_summary .= "5' flanking bp hit\t5' flanking align ratio\t3' flanking bp hit\t3' flanking align ratio\t";
$header_summary .= "protein coding\tdb protein length\tq protein length (predicted)\talign length\t\%similarity\t\%coverage\tscore\tflanking seq length for initial search\n";

my $r = $header_summary;

my $cnthit_with_neighbor = 0;
my $cnthit_wo_neighbor = 0;
foreach my $A (@{$AoA}){
	if($A->[2] !~ /scaffold/i){
		if($A->[39] && $A->[39] ne '-' && $A->[3] ne '-' && $A->[5] ne '-' && $A->[3] =~ /\d/ && $A->[5] =~ /\d/){
			if($A->[39] < 5000){
				$A->[22] .= " (may be complex or translocation)";
				$cnthit_wo_neighbor++;
			}
			else{
				$cnthit_with_neighbor++;
			}
		}
		$r .= join("\t", @{$A})."\n";
	}
}
foreach my $A (@{$AoA}){
	if($A->[2] =~ /scaffold/i){
		if($A->[39] && $A->[39] ne '-' && $A->[3] ne '-' && $A->[5] ne '-' && $A->[3] =~ /\d/ && $A->[5] =~ /\d/){
			if($A->[39] < 5000){
				$A->[22] .= " (may be complex or translocation)";
				$cnthit_wo_neighbor++;
			}
			else{
				$cnthit_with_neighbor++;
			}
		}
		$r .= join("\t", @{$A})."\n";
	}
}

print "\n! stats for the neighboring flanking seq alignment\n";
print "! [$cnthit_with_neighbor] with 20-5 kb (probably within synteny)\n";
#print "! [$cnthit_wo_neighbor] with 1 kb\n\n";

$log_stat .= "\nalignment comfirmed for the neighboring flanking seq\n";
$log_stat .= "20-5 kb\t$cnthit_with_neighbor\t*within synteny\n";
$log_stat .= "1 kb\t$cnthit_wo_neighbor\t*may be translocated\n";

if($r){
	open(my $rfh, ">", $rfile_final);
	print $rfh $r;
	close $rfh;
	print "! output [$rfile_final]\n";
}
if($orf_fasta){
	open(my $rfh, ">", $rorf_final);
	print $rfh $orf_fasta;
	close $rfh;
	print "! output [$rorf_final]\n";
}
if($orf_gff){
	open(my $rfh, ">", $rgff_final);
	print $rfh $orf_gff;
	close $rfh;
	print "! output [$rgff_final]\n";
}
if($log_stat){
	open(my $rfh, ">", $log_final);
	print $rfh $log_stat;
	close $rfh;
	print "! output [$log_final]\n";
}

}


#-------------------------------------------------------------------------------
sub CollectPrevResult{
my $file = shift;

my $hash = {};
if(-e $file){
	open(my $fh, "<", $file);
	my $cnt = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		elsif($line =~ /directory/ && $line =~ /dbfasta/){
			next;
		}
		
		my @A = split(/\t/, $line);
		my $numA = @A;
		if($A[22] && $A[22] !~ /missing border/ && ! $hash->{$A[23]}{P} && $numA > 25){
			if($A[25] eq '0'){
				$A[25] = "-";
			}
			if($A[39] && $A[39] =~ /\d/ && $A[39] !~ /\D/){
				if($A[22] =~ /present/ || $A[22] =~ /insert/){
					if($A[39] eq '20000'){
						if($A[22] !~ /collapse/ && $A[22] !~ /partly/ && $A[22] !~ /insert/){
							if($A[34] && $A[34] ne '0' && $A[34] ne '.' && $A[34] ne '-'){
								$hash->{$A[23]}{P} = join("\t", @A);
								$hash->{$A[23]}{i} = $A[39];
							}
							else{
								$hash->{$A[23]}{P2} = join("\t", @A);
								$hash->{$A[23]}{i} = $A[39];
							}
						}
	#					elsif($A[22] =~ /insertion/){
	#						if($A[22] =~ /2kb/ || $A[22] =~ /1kb/ || $A[22] =~ /500bp/){
	#							$hash->{$A[23]}{P1} = join("\t", @A);
	#							$hash->{$A[23]}{i} = $initspan;
	#						}
	#					}
	#					else{
	#						if(! $hash->{$A[23]}{P3}){
	#							$hash->{$A[23]}{P3} = join("\t", @A);
	#							$hash->{$A[23]}{i} = $initspan;
	#						}
	#					}
					}
					else{
						if($A[22] !~ /collapse/ && $A[22] !~ /partly/ && $A[22] !~ /insert/){
							if($A[34] && $A[34] ne '0' && $A[34] ne '.' && $A[34] ne '-'){
								$hash->{$A[23]}{P} = join("\t", @A);
								$hash->{$A[23]}{i} = $A[39];
							}
							else{
								$hash->{$A[23]}{P0} = join("\t", @A);
								$hash->{$A[23]}{i} = $A[39];
							}
						}
						else{
							if(! $hash->{$A[23]}{P1}){
								$hash->{$A[23]}{P1} = join("\t", @A);
								$hash->{$A[23]}{i} = $A[39];
							}
						}
					}
				}
				elsif($A[22] =~ /absent/){
					$hash->{$A[23]}{A} = join("\t", @A);
					$hash->{$A[23]}{i} = $A[39];
				}
				else{
					$hash->{$A[23]}{A} = join("\t", @A);
					$hash->{$A[23]}{i} = $A[39];
				}
			}
		}
		$cnt++;
	}
	close $fh;
}
else{
	print "! skip [$file]...\n";
}

return $hash;
}


#-------------------------------------------------------------------------------
sub CollectResult{
my $file = shift;
my $hash = shift;
my $initspan = shift;
my $j = shift;
my $orf_fasta = shift;
my $rfile_gff = shift;
my $qpref = shift;
my $lowth = shift;
my $upth = shift;

my $horf = {};
if(-e $orf_fasta){
#	print " reading [$orf_fasta]...\n";
	open(my $fh, "<", $orf_fasta);
	my $ID = "";
	my $seq = "";
	my $cnt = 0;
	my $seg = 1000;
	my $add = $seg;
	my $msw = 0;
	my $rfasta = "";
	my $nrseq = {};
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\>/){
			if($seq){
				my $tmp_qpref = $qpref."_";
				my $gid = $ID;
				$gid =~ s/$tmp_qpref//;
				$gid =~ s/homolog_//;
				
				if($gid =~ /_/){
					my @tmp = split(/_/, $gid);
					$gid = $tmp[0];
				}
				if($gid =~ /\.t/){
					my @tmp = split(/\.t/, $gid);
					if($tmp[1] && $tmp[1] =~ /\d/ && $tmp[1] !~ /\D/){
						$gid = $tmp[0];
					}
				}
				
				unless($nrseq->{$ID}){
					$horf->{$gid}{num} += 1;
					$horf->{$gid}{fasta} .= ">".$ID."\n".$seq."\n";
					$rfasta .= ">".$ID."\n".$seq."\n";
					$nrseq->{$ID} = 1;
				}
			}
			
			$ID = $line;
			$ID =~ s/\>//;
			if($ID =~ /_nuclear_nuclear/){
				$msw = 1;
				my @tmp = split(/_nuclear/, $ID);
				my @RID;
				foreach my $str (@tmp){
					if($str){
						push(@RID, $str);
					}
				}
				$ID = join("_nuclear", @RID);
			}
			$seq = "";
			$cnt++;
		}
		else{
			$line =~ s/\.//g;
			if($line){
				$seq .= $line;
			}
		}
	}
	close $fh;
	
	if($seq){
		my $tmp_qpref = $qpref."_";
		my $gid = $ID;
		$gid =~ s/$tmp_qpref//;
		$gid =~ s/homolog_//;
		
		if($gid =~ /_/){
			my @tmp = split(/_/, $gid);
			$gid = $tmp[0];
		}
		if($gid =~ /\.t/){
			my @tmp = split(/\.t/, $gid);
			if($tmp[1] && $tmp[1] =~ /\d/ && $tmp[1] !~ /\D/){
				$gid = $tmp[0];
			}
		}
		
		unless($nrseq->{$ID}){
			$horf->{$gid}{num} += 1;
			$horf->{$gid}{fasta} .= ">".$ID."\n".$seq."\n";
			$rfasta .= ">".$ID."\n".$seq."\n";
			$nrseq->{$ID} = 1;
		}
	}
	
	if($rfasta && $msw eq '1'){
		open(my $rfh, ">", $orf_fasta);
		print $rfh $rfasta;
		close $rfh;
		print " [$orf_fasta] ID fixed\n";
	}
}

my $hgff = {};
my $t2g = {};
my $g2t = {};
if(-e $rfile_gff){
#	print " reading [$rfile_gff]...\n";
	open(my $fh, "<", $rfile_gff);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line && $line !~ /\#\#/){
			my @A = split(/\t/, $line);
			if(! $A[2] || ! $A[8]){
				next;
			}
			
			my @tag = split(/\;/, $A[8]);
			my $gid;
			my $tid;
			
			if($A[2] eq 'gene'){
				foreach my $val (@tag){
					if($val =~ /ID\=/){
						$gid = $val;
						$gid =~ s/ID\=//;
						last;
					}
				}
				
				my $tmp_qpref = $qpref."_";
				my $gidx = $gid;
				$gidx =~ s/$tmp_qpref//;
				$gidx =~ s/homolog_//;
				
				if($gidx =~ /_/){
					my @tmp = split(/_/, $gidx);
					$gidx = $tmp[0];
				}
				if($gidx =~ /\.t/){
					my @tmp = split(/\.t/, $gidx);
					if($tmp[1] && $tmp[1] =~ /\d/ && $tmp[1] !~ /\D/){
						$gidx = $tmp[0];
					}
				}
				
				$hgff->{$gidx}{gene} = $line."\n";
			}
			elsif($A[2] eq 'mRNA' || $A[2] eq 'transcript'){
				foreach my $val (@tag){
					if($val =~ /ID\=/){
						$tid = $val;
						$tid =~ s/ID\=//;
					}
					if($val =~ /Parent\=/){
						$gid = $val;
						$gid =~ s/Parent\=//;
					}
					if($tid && $gid){
						last;
					}
				}
				
				my $tmp_qpref = $qpref."_";
				my $gidx = $gid;
				$gidx =~ s/$tmp_qpref//;
				$gidx =~ s/homolog_//;
				
				if($gidx =~ /_/){
					my @tmp = split(/_/, $gidx);
					$gidx = $tmp[0];
				}
				if($gidx =~ /\.t/){
					my @tmp = split(/\.t/, $gidx);
					if($tmp[1] && $tmp[1] =~ /\d/ && $tmp[1] !~ /\D/){
						$gidx = $tmp[0];
					}
				}
				
				$t2g->{$tid} = $gidx;
				$g2t->{$gidx} .= $tid."\n";
				$hgff->{$gidx}{transcript}{$tid} = $line."\n";
			}
			else{
				foreach my $val (@tag){
					if($val =~ /Parent\=/){
						$tid = $val;
						$tid =~ s/Parent\=//;
						last;
					}
				}
				if(defined $tid){
					my $gidx = $t2g->{$tid};
					$hgff->{$gidx}{CDSexon}{$tid} .= $line."\n";
				}
			}
		}
	}
	close $fh;
}

if(-e $file){
	open(my $fh, "<", $file);
	my $cnt = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		elsif($line =~ /directory/ && $line =~ /dbfasta/){
			next;
		}
		
		my @A = split(/\t/, $line);
		my $numA = @A;
		if($A[22] && ! $hash->{$A[23]}{P} && $numA > 25){
			if($A[25] eq '0'){
				$A[25] = "-";
			}
			if(defined $A[22]){
				my $null_gff = 0;
				if($horf->{$A[23]}{fasta}){
					if(! $hgff->{$A[23]}{gene} || ! $hgff->{$A[23]}{transcript}){
#						print " - found fasta but missing Gff for [$A[23]]...\n";
						$null_gff = 1;
						$hash->{missing_gff} += 1;
					}
					else{
						$hash->{with_gff} += 1;
					}
				}
				
				if($j == 0){
					if($A[22] =~ /present/ || $A[22] =~ /insert/){
						my $promoterutr_judge = 0;
	#					my $lowth = 0.95;
	#					my $upth = 1.05;
						
						if(defined $A[25] && $A[25] =~ /\;/){
							# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
							my @tmpA = split(/\;/, $A[25]);
							if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
								if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
									$promoterutr_judge++;
								}
							}
						}
						if(defined $A[27] && $A[27] =~ /\;/){
							# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
							my @tmpA = split(/\;/, $A[27]);
							if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
								if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
									$promoterutr_judge++;
								}
							}
						}
						
	#					if($A[22] !~ /collapse/ && $A[22] !~ /partly/ && $A[22] !~ /insert/ && $A[22] !~ /missing border/ && $A[22] !~ /but not n-BDBH/ && $promoterutr_judge == 2){
						if($A[22] !~ /collapse/ && $A[22] !~ /partly/ && $A[22] !~ /insert/ && $A[22] !~ /missing border/ && $promoterutr_judge == 2){
							if($A[34] && $A[34] ne '0' && $A[34] ne '.' && $A[34] ne '-'){
								$hash->{$A[23]}{P} = join("\t", @A);
								$hash->{$A[23]}{i} = $initspan;
								
								if($horf->{$A[23]}{fasta}){
									$hash->{$A[23]}{orf} = $horf->{$A[23]}{fasta};
									if($null_gff == 0){
										$hash->{$A[23]}{pgff} = $hgff->{$A[23]}{gene};
										
										my @TID = split(/\n/, $g2t->{$A[23]});
										foreach my $tid (@TID){
											$hash->{$A[23]}{pgff} .= $hgff->{$A[23]}{transcript}{$tid}.$hgff->{$A[23]}{CDSexon}{$tid};
										}
									}
								}
							}
							else{
								$hash->{$A[23]}{P2} = join("\t", @A);
								$hash->{$A[23]}{i} = $initspan;
								
								if($horf->{$A[23]}{fasta}){
									$hash->{$A[23]}{orf} = $horf->{$A[23]}{fasta};
									if($null_gff == 0){
										$hash->{$A[23]}{pgff} = $hgff->{$A[23]}{gene};
										
										my @TID = split(/\n/, $g2t->{$A[23]});
										foreach my $tid (@TID){
											$hash->{$A[23]}{pgff} .= $hgff->{$A[23]}{transcript}{$tid}.$hgff->{$A[23]}{CDSexon}{$tid};
										}
									}
								}
							}
						}
					}
				}
				else{		# if($j > 0){
					#print " $j | $A[23] | $A[22] | $A[21]\n";
					if($A[22] !~ /collapse/ && $A[22] !~ /partly/ && $A[22] !~ /insert/ && $A[22] !~ /missing border/ && $A[22] !~ /but not n-BDBH/){
						if($A[34] && $A[34] ne '0' && $A[34] ne '.' && $A[34] ne '-'){
							$hash->{$A[23]}{P} = join("\t", @A);
							$hash->{$A[23]}{i} = $initspan;
							
							if($horf->{$A[23]}{fasta}){
								$hash->{$A[23]}{orf} = $horf->{$A[23]}{fasta};
								if($null_gff == 0){
									$hash->{$A[23]}{pgff} = $hgff->{$A[23]}{gene};
									
									my @TID = split(/\n/, $g2t->{$A[23]});
									foreach my $tid (@TID){
										$hash->{$A[23]}{pgff} .= $hgff->{$A[23]}{transcript}{$tid}.$hgff->{$A[23]}{CDSexon}{$tid};
									}
								}
							}
						}
						else{
							$hash->{$A[23]}{P0} = join("\t", @A);
							$hash->{$A[23]}{i} = $initspan;
							
							if($horf->{$A[23]}{fasta}){
								$hash->{$A[23]}{orf} = $horf->{$A[23]}{fasta};
								if($null_gff == 0){
									$hash->{$A[23]}{pgff} = $hgff->{$A[23]}{gene};
									
									my @TID = split(/\n/, $g2t->{$A[23]});
									foreach my $tid (@TID){
										$hash->{$A[23]}{pgff} .= $hgff->{$A[23]}{transcript}{$tid}.$hgff->{$A[23]}{CDSexon}{$tid};
									}
								}
							}
						}
					}
					else{
						if($j == 1){
							my $judge_record = "false";
							if(! $hash->{$A[23]}{P1}){
								$judge_record = "true";
							}
							else{
								my @PrevA = split(/\t/, $hash->{$A[23]}{P1});
								if(defined $PrevA[21] && $PrevA[21] =~ /\d/ && defined $A[21] && $A[21] =~ /\d/){
									if($A[21] > $PrevA[21]){
										$judge_record = "true";
										$hash->{$A[23]}{orf} = "";
										$hash->{$A[23]}{pgff} = "";
									}
								}
							}
							
							if($judge_record eq 'true'){
								$hash->{$A[23]}{P1} = join("\t", @A);
								$hash->{$A[23]}{i} = $initspan;
								
								if($horf->{$A[23]}{fasta}){
									$hash->{$A[23]}{orf} = $horf->{$A[23]}{fasta};
									if($null_gff == 0){
										$hash->{$A[23]}{pgff} = $hgff->{$A[23]}{gene};
										
										my @TID = split(/\n/, $g2t->{$A[23]});
										foreach my $tid (@TID){
											$hash->{$A[23]}{pgff} .= $hgff->{$A[23]}{transcript}{$tid}.$hgff->{$A[23]}{CDSexon}{$tid};
										}
									}
								}
							}
						}
						else{
							my $judge_record = "false";
							if(! $hash->{$A[23]}{P1}){
								$judge_record = "true";
							}
							else{
								my @PrevA = split(/\t/, $hash->{$A[23]}{P1});
								
								if($PrevA[22] =~ /insert/){
#									if($A[23] eq 'GlymaJER.02G003865.1'){
#										print " $A[23] | $PrevA[22] | $A[22]\n";
#									}
									
									if($A[22] =~ /present/ || $A[22] =~ /insert/){
#										if($PrevA[22] =~ /but not n-BDBH/){
										if($A[22] !~ /but not n-BDBH/){
											if(defined $PrevA[21] && $PrevA[21] =~ /\d/ && defined $A[21] && $A[21] =~ /\d/){
												if($A[21] > $PrevA[21]){
													$judge_record = "true";
													$hash->{$A[23]}{orf} = "";
													$hash->{$A[23]}{pgff} = "";
												}
											}
										}
#										elsif($A[22] !~ /but not n-BDBH/){
#											if(defined $PrevA[21] && $PrevA[21] =~ /\d/ && defined $A[21] && $A[21] =~ /\d/){
#												if($A[21] > $PrevA[21]){
#													$judge_record = "true";
#													$hash->{$A[23]}{orf} = "";
#													$hash->{$A[23]}{pgff} = "";
#												}
#											}
#										}
									}
								}
								elsif($PrevA[22] =~ /collapse/ || $PrevA[22] =~ /partly/){
									if($A[22] =~ /present/){
#										if($PrevA[22] =~ /but not n-BDBH/){
										if($A[22] !~ /but not n-BDBH/){
											if(defined $PrevA[21] && $PrevA[21] =~ /\d/ && defined $A[21] && $A[21] =~ /\d/){
												if($A[21] > $PrevA[21]){
													$judge_record = "true";
													$hash->{$A[23]}{orf} = "";
													$hash->{$A[23]}{pgff} = "";
												}
											}
										}
#										elsif($A[22] !~ /but not n-BDBH/){
#											if(defined $PrevA[21] && $PrevA[21] =~ /\d/ && defined $A[21] && $A[21] =~ /\d/){
#												if($A[21] > $PrevA[21]){
#													$judge_record = "true";
#													$hash->{$A[23]}{orf} = "";
#													$hash->{$A[23]}{pgff} = "";
#												}
#											}
#										}
									}
								}
								elsif($PrevA[22] =~ /missing border/){
#									if($A[23] eq 'GlymaJER.01G000135.1'){
#										print " $A[23] | $PrevA[22] | $A[22]\n";
#									}
									
									if($A[22] =~ /present/ || $A[22] =~ /insert/){
										if($A[22] !~ /but not n-BDBH/){
											$judge_record = "true";
											$hash->{$A[23]}{orf} = "";
											$hash->{$A[23]}{pgff} = "";
										}
									}
								}
								else{
									if($A[22] eq 'present but not n-BDBH' && $PrevA[22] eq 'present but not n-BDBH'){
										$judge_record = "false";
									}
									elsif($A[22] =~ /present/){
										if($PrevA[22] =~ /but not n-BDBH/){
											if(defined $PrevA[21] && $PrevA[21] =~ /\d/ && defined $A[21] && $A[21] =~ /\d/){
												if($A[21] > $PrevA[21]){
													$judge_record = "true";
													$hash->{$A[23]}{orf} = "";
													$hash->{$A[23]}{pgff} = "";
												}
											}
										}
										elsif($A[22] !~ /but not n-BDBH/){
											if(defined $PrevA[21] && $PrevA[21] =~ /\d/ && defined $A[21] && $A[21] =~ /\d/){
												if($A[21] > $PrevA[21]){
													$judge_record = "true";
													$hash->{$A[23]}{orf} = "";
													$hash->{$A[23]}{pgff} = "";
												}
											}
										}
									}
								}
							}
							
							if($judge_record eq 'true'){
								$hash->{$A[23]}{P1} = join("\t", @A);
								$hash->{$A[23]}{i} = $initspan;
								
								if($horf->{$A[23]}{fasta}){
									$hash->{$A[23]}{orf} = $horf->{$A[23]}{fasta};
									if($null_gff == 0){
										$hash->{$A[23]}{pgff} = $hgff->{$A[23]}{gene};
										
										my @TID = split(/\n/, $g2t->{$A[23]});
										foreach my $tid (@TID){
											$hash->{$A[23]}{pgff} .= $hgff->{$A[23]}{transcript}{$tid}.$hgff->{$A[23]}{CDSexon}{$tid};
										}
									}
								}
							}
						}
					}
				}
			}
			elsif($A[22] =~ /absent/){
				$hash->{$A[23]}{A} = join("\t", @A);
				$hash->{$A[23]}{i} = $initspan;
			}
			else{
				$hash->{$A[23]}{A} = join("\t", @A);
				$hash->{$A[23]}{i} = $initspan;
			}
		}
		$cnt++;
	}
	close $fh;
}

return $hash;
}


#------------------------------------------------------------------------
sub Open_falist{
my $file = shift;
my $wpath = shift;

print "\n! reading query fasta list [$file]...\n";
open(my $fh, "<", $file) or die;
my $status = "-";
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;

#	fasta	psl
#	Gmax_508_v4.0.fasta
#	Gmax_Enrei_pseudomol_v3.24.fasta
	
	if(! $line || $line =~ /\#/){
		next;
	}
	
	my @A;
	if($line =~ /,/){
		@A = split(/,/, $line);
	}
	elsif($line =~ /\t/){
		@A = split(/\t/, $line);
	}
	else{
		@A = split(/\s/, $line);
	}
	
	my $info = "";
	my $qfasta = "";
	if($A[0] && $A[0] =~ /\.fa/i){
		my $fpath = $A[0];
		my @tmp = split(/\//, $fpath);
		my $ntmp = @tmp;
		my $fname = $tmp[$ntmp - 1];
		
		if(-e $fpath){
			$hash->{$fname}{fasta} = $fpath;
		}
		else{
			if($fpath =~ /\.\//){
				$fpath =~ s/\.\///;
				$fpath = $wpath."/".$fpath;
			}
			else{
				$fpath = $wpath."/".$fpath;
			}
			if(-e $fpath){
				$hash->{$fname}{fasta} = $fpath;
			}
		}
		
		if(! $hash->{$fname}{fasta}){
			print "! missing [$fpath]...\n";
			$status = "missing";
			last;
		}
		else{
			$info .= " - [$fname] <fasta>";
			$qfasta = $fname;
			if(! -e $fname){
				system("ln -s $fpath $fname");
			}
		}
	}
	else{
		next;
	}
	
	print "$info\n";
}
close $fh;

return ($hash, $status);
}


#------------------------------------------------------------------------
sub Read_qgenelist{
my $qgene_list = shift;
my $gff3 = shift;

print "! reading gene ID list [$qgene_list]...\n";
open(my $qfh, "<", $qgene_list) or die;
my $hash = {};
while(my $line = <$qfh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
#		print "! missing line\n";
		next;
	}
	elsif($line =~ /gid,chr,pos0/){
		next;
	}
	else{
		my @Char = split(//, $line);
		if($Char[0] =~ /\#/){
			next;
		}
	}
	
	my @A;
	my $qid;
	if($line =~ /\t/){
		@A = split(/\t/, $line);
		$qid = $A[0];
	}
	elsif($line =~ /,/){
		@A = split(/,/, $line);
		$qid = $A[0];
	}
	else{
		$qid = $line;
	}
	
	if($qid){
		$hash->{$qid} = 1;
	}
}
close $qfh;

print "! reading Gff [$gff3]...\n";
open(my $fh, "<", $gff3) or die;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
#		print "! missing line\n";
		next;
	}
	else{
		my @Char = split(//, $line);
		if($Char[0] =~ /\#/){
			next;
		}
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	
	if($A[2] eq 'gene'){
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		
		if($hash->{$gid}){
			$hash->{$gid} = $gid.",".$A[0].",".$A[3].",".$A[4].",".$A[6];
			print " - [$gid] <OK>\n";
		}
	}
}
close $fh;

return $hash;
}


#------------------------------------------------------------------------
sub Open_gff2{
my $gff3 = shift;
my $mode = shift;

if($mode && $mode eq 'makelist'){
	print "\n! reading Gff [$gff3] to make list...\n";
}
else{
	print "! reading Gff [$gff3]...\n";
}

open(my $fh, "<", $gff3) or die;
my $g2t = {};
my $t2g = {};
my $hash = {};
my @GID;
my $gcnt = 0;
my @L;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
#		print "! missing line\n";
		next;
	}
	else{
		my @Char = split(//, $line);
		if($Char[0] =~ /\#/){
			next;
		}
	}
	
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	
	if($A[2] eq 'gene'){
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$gid = $val;
				$gid =~ s/ID\=//;
				last;
			}
		}
		$gcnt++;
		
		push(@GID, $gid);
		
		$hash->{$gid}{data} = $gid.",".$A[0].",".$A[3].",".$A[4].",".$A[6];
	}
	elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA' || $A[2] eq 'tRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'rRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'snRNA' || $A[2] eq 'microRNA'){
		my $tid;
		my $gid;
		foreach my $val (@tag){
			if($val =~ /ID\=/){
				$tid = $val;
				$tid =~ s/ID\=//;
			}
			elsif($val =~ /Parent\=/){
				$gid = $val;
				$gid =~ s/Parent\=//;
			}
			if($tid && $gid){
				last;
			}
		}
		
		$g2t->{$gid} .= $tid."\n";
		$t2g->{$tid} = $gid;
		$hash->{$gid}{num_variant} += 1;
	}
	
	push(@L, $line);
}
close $fh;

foreach my $line (@L){
	my @A = split(/\t/, $line);
	my @tag = split(/\;/, $A[8]);
	
#	elsif($A[2] eq 'exon' || $A[2] eq 'CDS' || $A[2] eq 'start_codon' || $A[2] eq 'stop_codon'){
	if($A[2] eq 'CDS'){
		my $tid;
		foreach my $val (@tag){
			if($val =~ /Parent\=/){
				$tid = $val;
				$tid =~ s/Parent\=//;
			}
		}
		
		my @tmp = split(/,/, $tid);
		if($tid =~ /AT/){
			$tid = $tmp[0];
		}
		
		unless($t2g->{$tid}){
			print "! missing gid for [$tid] [$gff3]\n";
			sleep(1);
		}
		
		my $gid = $t2g->{$tid};
		$hash->{$gid}{num_CDS} += 1;
	}
}

print "  [$gcnt] genes\n";

my $r = "gid,chr,pos0,pos1,strand,num_variant,total_num_CDS\n";
my $numpc = 0;
my $numnc = 0;
my $numpc_tr = 0;
my $hcnt = {};
foreach my $gid (@GID){
	unless($hash->{$gid}{num_variant}){
		$hash->{$gid}{num_variant} = 0;
	}
	unless($hash->{$gid}{num_CDS}){
		$hash->{$gid}{num_CDS} = 0;
		$numnc++;
	}
	else{
		$numpc++;
		$numpc_tr += $hash->{$gid}{num_variant};
	}
	
	my $tmp = $hash->{$gid}{data}.",".$hash->{$gid}{num_variant}.",".$hash->{$gid}{num_CDS};
	my @B = split(/,/, $tmp);
	$hcnt->{$B[1]} += 1;
	$r .= $tmp."\n";
}

print "  [$numpc] protein-coding, [$numpc_tr] transcripts\n";
print "  [$numnc] non-coding\n";

if($mode && $mode eq 'makelist'){
	my $gffpref = $gff3;
	$gffpref =~ s/\.gff3\.gz//;
	$gffpref =~ s/\.gff\.gz//;
	$gffpref =~ s/\.gff3//;
	$gffpref =~ s/\.gff//;
	
	my $rflist = "summary_gene_".$gffpref.".csv";
	open(my $rfh, ">", $rflist);
	print $rfh $r;
	close $rfh;
	print "! output [$rflist]\n";
	
	return $rflist;
}
else{
	my $alias_info = "alias\tID\n";
	my @TID = keys(%{$t2g});
	@TID = sort {$a cmp $b} @TID;
	
	my $halias = {};
	foreach my $tid (@TID){
		unless($halias->{$tid}){
			$alias_info .= "$tid\t$t2g->{$tid}\n";
			$halias->{$tid} = 1;
		}
	}
	
	my $rh = {};
	$rh->{g2t} = $g2t;
	$rh->{t2g} = $t2g;
	$rh->{t2g_alias} = $alias_info;
	$rh->{GID} = \@GID;
	$rh->{gid_txt} = join("\n", @GID);
	$rh->{ghash} = $hash;
	
	return $rh;
}

}


#-------------------------------------------------------------------------------
sub CollectPrevJudge_v3{
my $file = shift;
my $hash = shift;
my $i = shift;
my $j = shift;
my $gff3 = shift;
my $hbinpath = shift;
my $refgenome = shift;
my $dbfasta = shift;
my $status = shift;
my $lowth = shift;
my $upth = shift;

if(-e $file){
	print "! reading previous result [$file]...\n";
	open(my $fh, "<", $file);
	my @L;
	my $cnt = 0;
	my $prev_ver = "false";		# result generated with version 1.01
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		elsif($cnt == 0){
			my @A = split(/\t/, $line);
			my $numA = @A;
			
			if($numA < 39 && $line !~ /db protein length/){		# lacking the 'db protein length' column in the ver1.01
				print "! num columns=[$numA], this is generated with ver1.01\n";
				$prev_ver = "true";
			}
		}
		push(@L, $line);
		$cnt++;
	}
	close $fh;
	
	$cnt = 0;
	if($status eq 'current' && $prev_ver eq 'true'){
		print "! adding 'db protein length' column to [$file]...\n";
		
		my $dbprotein = $refgenome."_protein.fasta";
		my $hdbprot = {};
		unless(-e $dbprotein){
			my $cmd3 = "$hbinpath->{gffread} $gff3 -g $dbfasta -y $dbprotein";
			if(system($cmd3) != 0){
				print "! gffread failed...\n";
				die;
			}
		}
		if(-e $dbprotein){
			open(my $fh, "<", $dbprotein) or die;
			my $cnt_prot = 0;
			my $ID;
			my $seq;
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				my @A = split(/\t/, $line);
				if($line =~ /\>/){
					unless($cnt_prot == 0){
						if($hdbprot->{$ID}){
							print "! duplicated seq ID : [$ID]\n";
						}
						
						my $len = length($seq);
						$hdbprot->{$ID}{seq} = $seq;
						$hdbprot->{$ID}{len} = $len;
					}
					
					$ID = $line;
					$ID =~ s/\>//;
					my @tmp = split(/\s/, $ID);
					$ID = $tmp[0];
					$seq = "";
					$cnt_prot++;
				}
				else{
					$line =~ s/\.//g;
					if($line){
						$seq .= $line;
					}
				}
			}
			close $fh;

			if($seq){
				if($hdbprot->{$ID}){
					print "! duplicated seq ID : [$ID]\n";
				}
				
				my $len = length($seq);
				$hdbprot->{$ID}{seq} = $seq;
				$hdbprot->{$ID}{len} = $len;
			}
		}
		else{
			print "! missing [$dbprotein]...\n";
			die;
		}
		
		my $g2t = {};
		my $t2g = {};
		if($gff3){
			open(my $fh, "<", $gff3) or die;
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				
				if($line =~ /\#/){
					next;
				}
				
				my @A = split(/\t/, $line);
				unless($line){
			#		print "! missing line\n";
					next;
				}
				
				my @tag = split(/\;/, $A[8]);
				
				if($A[2] eq 'gene'){
					my $gid;
					foreach my $val (@tag){
						if($val =~ /ID\=/){
							$gid = $val;
							$gid =~ s/ID\=//;
							last;
						}
					}
				}
				elsif($A[2] eq 'transcript' || $A[2] eq 'mRNA' || $A[2] eq 'tRNA' || $A[2] eq 'snoRNA' || $A[2] eq 'rRNA' || $A[2] eq 'SRP_RNA' || $A[2] eq 'snRNA' || $A[2] eq 'microRNA'){
					my $tid;
					my $gid;
					foreach my $val (@tag){
						if($val =~ /ID\=/){
							$tid = $val;
							$tid =~ s/ID\=//;
						}
						elsif($val =~ /Parent\=/){
							$gid = $val;
							$gid =~ s/Parent\=//;
						}
					}
					$g2t->{$gid} .= $tid."\n";
					$t2g->{$tid} = $gid;
				}
			}
			close $fh;
		}
		
		my $revl = "";
		my $cnt_update = 0;
		foreach my $line (@L){
			my @A = split(/\t/, $line);
			my $numA = @A;
			
			if($line =~ /directory/ && $line =~ /dbfasta/){
				my @H;
				for(my $i = 0; $i <= 32; $i++){
					push(@H, $A[$i]);
				}
				push(@H, "db protein length");
				
				for(my $i = 33; $i < $numA; $i++){
					push(@H, $A[$i]);
				}
				$revl .= join("\t", @H)."\n";
			}
			else{
				my @revD;
				for(my $i = 0; $i <= 32; $i++){
					push(@revD, $A[$i]);
				}
				
				my $gid = $A[23];
				my $eachdbprotlen;
				if($g2t->{$gid}){
					my @TID = split(/\n/, $g2t->{$gid});
					foreach my $tid (@TID){
						if($hdbprot->{$tid}{len}){
							$eachdbprotlen .= $hdbprot->{$tid}{len}.",";
						}
					}
				}
				if($eachdbprotlen){
					push(@revD, $eachdbprotlen);
					$cnt_update++;
				}
				else{
					push(@revD, "-");
				}
				
				for(my $i = 33; $i < $numA; $i++){
					push(@revD, $A[$i]);
				}
				$revl .= join("\t", @revD)."\n";
				
				if($i == 0 || $j == 0){
					if($A[22] =~ /present/ && $A[22] !~ /collapsed/ && $A[22] !~ /partly/ && $A[19] ne '0'){
						if($A[38] && $A[38] ne '-' && $A[38] ne '.' && $A[38] =~ /\d/){				# if unable to predict protein then analyze again
							$hash->{$A[23]} = 1;
						}
					}
				}
				else{
					if($A[22] =~ /present/){
						$hash->{$A[23]} = 1;
					}
				}
			}
			$cnt++;
		}
		
		print "! [$cnt_update] updated\n";
		
		if($revl){
			my $bkup = $file.".prev";
			unless(-e $bkup){
				system("mv $file $bkup");
			}
			else{
				system("rm $file");
			}
			
			open(my $rfh, ">", $file);
			print $rfh $revl;
			close $rfh;
		}
	}
	elsif($status eq 'current' && $prev_ver eq 'false'){
		foreach my $line (@L){
			if($line =~ /directory/ && $line =~ /dbfasta/){
				next;
			}
			
			my @A = split(/\t/, $line);
			if($j == 0){
				if($A[22] eq 'present' && $A[19] ne '0'){
					my $promoterutr_judge = 0;
#					my $lowth = 0.95;
#					my $upth = 1.05;
					
					if(defined $A[25] && $A[25] =~ /\;/){
						# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
						my @tmpA = split(/\;/, $A[25]);
						if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
							if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
								$promoterutr_judge++;
							}
						}
					}
					if(defined $A[27] && $A[27] =~ /\;/){
						# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
						my @tmpA = split(/\;/, $A[27]);
						if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
							if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
								$promoterutr_judge++;
							}
						}
					}
					
					if($promoterutr_judge == 2){
						$hash->{$A[23]} = 1;
					}
					else{
						$hash->{$A[23]} = -1;
					}
				}
				elsif($A[22] eq 'present but not n-BDBH' && $A[19] ne '0'){
					my $promoterutr_judge = 0;
#					my $lowth = 0.95;
#					my $upth = 1.05;
					
					if(defined $A[25] && $A[25] =~ /\;/){
						# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
						my @tmpA = split(/\;/, $A[25]);
						if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
							if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
								$promoterutr_judge++;
							}
						}
					}
					if(defined $A[27] && $A[27] =~ /\;/){
						# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
						my @tmpA = split(/\;/, $A[27]);
						if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
							if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
								$promoterutr_judge++;
							}
						}
					}
					
					if($promoterutr_judge == 2){
						$hash->{$A[23]} = -2;		# -2
					}
					else{
						$hash->{$A[23]} = -1;
					}
				}
			}
			elsif($j == 1){
				if($A[22] eq 'present but not n-BDBH' && $A[19] ne '0'){
					my $promoterutr_judge = 0;
#					my $lowth = 0.95;
#					my $upth = 1.05;
					
					if(defined $A[25] && $A[25] =~ /\;/){
						# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
						my @tmpA = split(/\;/, $A[25]);
						if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
							if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
								$promoterutr_judge++;
							}
						}
					}
					if(defined $A[27] && $A[27] =~ /\;/){
						# ratio_hit; ratio_span; rev_ratio_span; P2Gdist; span_pos0; span_pos1
						my @tmpA = split(/\;/, $A[27]);
						if($tmpA[1] && $tmpA[2] && $tmpA[1] ne 'null' && $tmpA[2] ne 'null'){
							if($lowth <= $tmpA[1] && $lowth <= $tmpA[2] && $tmpA[1] <= $upth && $tmpA[2] <= $upth){
								$promoterutr_judge++;
							}
						}
					}
					
					if($hash->{$A[23]} && $hash->{$A[23]} == -2){
						if($promoterutr_judge == 2){
							$hash->{$A[23]} = 1;		# 1
						}
						else{
							$hash->{$A[23]} = -1;
						}
					}
					else{
						if($promoterutr_judge == 2){
							$hash->{$A[23]} = -2;		# -2
						}
						else{
							$hash->{$A[23]} = -1;
						}
					}
				}
				elsif($A[22] !~ /missing border/ && $A[22] !~ /but not n-BDBH/){			# use all results except 'missing border' status
					if($A[22] =~ /present/){
						$hash->{$A[23]} = 1;
					}
				}
			}
			else{
				if($A[22] !~ /missing border/){			# use all results except 'missing border' status
					if($A[22] =~ /present/ || $A[22] =~ /insertion/){
						$hash->{$A[23]} = 1;
					}
				}
			}
			$cnt++;
		}
	}
	elsif($status eq 'prev' && $prev_ver eq 'false'){
		foreach my $line (@L){
			if($line =~ /directory/ && $line =~ /dbfasta/){
				next;
			}
			
			my @A = split(/\t/, $line);
			if($A[22] !~ /missing border/){			# use all results except 'missing border' status
				$hash->{$A[23]} = 1;
			}
			$cnt++;
		}
	}
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Search_absentJudge{
my $hash = shift;
my $genelist = shift;
my $tmplist = shift;

my $r;
my $cnt_present = 0;
my $cnt_absent = 0;
my $cnt_misproutr = 0;
if(-e $genelist){
	print "! reading entry list [$genelist]...\n";
	open(my $fh, "<", $genelist);
	my $cnt = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if(! $line || $line =~ /gid/ || $line =~ /total_num_CDS/){
			next;
		}
		
		my @A = split(/,/, $line);
		if(! defined $hash->{$A[0]}){
			$r .= $line."\n";
			$cnt_absent++;
		}
		elsif($hash->{$A[0]} == -1){
			$r .= $line."\n";
			$cnt_misproutr++;
			$cnt_absent++;
		}
		elsif($hash->{$A[0]} == -2){
			$r .= $line."\n";
			$cnt_absent++;
		}
		else{
			$cnt_present++;
		}
		$cnt++;
	}
	close $fh;
	
	if($cnt_misproutr > 0){
		print "! previous judge : P=[$cnt_present], other=[$cnt_absent ($cnt_misproutr)]\n";
	}
	else{
		print "! previous judge : P=[$cnt_present], other=[$cnt_absent]\n";
	}
}

if($r){
	open(my $rfh, ">", $tmplist);
	print $rfh $r;
	close $rfh;
}

return $cnt_absent;
}


#----------------------------------------------------------------------
sub Path2pref{
my $file = shift;

if($file && $file ne 'null'){
	my @tmp = split(/\//, $file);
	my $n = @tmp;
	$tmp[$n - 1] =~ s/\.fasta\.gz//;
	$tmp[$n - 1] =~ s/\.fa\.gz//;
	$tmp[$n - 1] =~ s/\.fasta//;
	$tmp[$n - 1] =~ s/\.fa//;
	$tmp[$n - 1] =~ s/\.gff3\.gz//;
	$tmp[$n - 1] =~ s/\.gff\.gz//;
	$tmp[$n - 1] =~ s/\.gff3//;
	$tmp[$n - 1] =~ s/\.gff//;
	return $tmp[$n - 1];
}
else{
	return "null";
}

}


#----------------------------------------------------------------------
sub CpFile{
my $file = shift;

if($file && $file ne 'null'){
	my @tmp = split(/\//, $file);
	my $n = @tmp;
	
	if(-e $tmp[$n - 1]){
		system("rm $tmp[$n - 1]");
	}
	
	if(-e $file){
		system("cp $file ./");
	}
	elsif(-e "../$file"){
		system("cp ../$file ./");
	}
	
	return $tmp[$n - 1];
}
else{
	return "null";
}

}


#----------------------------------------------------------
sub ADD{
my $file = shift;
my $str = shift;

if($str){
	open(my $fh, ">>", $file) or die;
	print $fh $str;
	close $fh;
	
	#print "! output [$file]\n";
}

}


#----------------------------------------------------------
sub Rm{
my $file = shift;

if($file && -e $file){
	system("rm $file");
}

}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;
my $mode = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	
	if(defined $mode && $mode eq 'v'){
		print "! output [$file]\n";
	}
}

}


#----------------------------------------------------------
sub APPEND{
my $file = shift;
my $str = shift;

open(my $fh, ">>", $file) or die;
print $fh $str;
close $fh;

#print "! output [$file]\n";

}


#-------------------------------------------------------------------------------
sub Delete{
my $file = shift;

if(-e $file){
	system("rm $file");
}

}


#---------------------------------------------------------------------
sub Search_app2{
my $hbin = shift;
my $APP = shift;
my $hpath = shift;
my $script_path = shift;
my $pipeline = shift;

my $tmp = "_Search_app_temp.txt";
for(my $i = 0; $i < 100; $i++){
	if(-e $tmp){
		$tmp = "_Search_app_temp.$i.txt";
	}
	if(! -e $tmp){
		last;
	}
}

unless($pipeline){
	print "! checking PATH of required programs...\n";
}
my $hash = {};
foreach my $app (@{$APP}){
	my $Bin = $hbin->{$app};
	if($hpath->{$app} && -e $hpath->{$app}){
		my @F = glob("$hpath->{$app}/*");
		foreach my $bin (@{$Bin}){
			foreach my $f (@F){
				if($f =~ /$bin/ && $f !~ /\.pl/){
					$hash->{$bin} = $f;
				}
			}
		}
	}
	else{
		foreach my $bin (@{$Bin}){
			system("which $bin > $tmp 2>&1");
			system("which $bin.pl >> $tmp 2>&1");
			system("find $script_path/bin | grep $bin >> $tmp 2>&1");
			
			open(my $fh, "<", $tmp);
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				
				if($line && $line =~ /$bin/i && $line !~ /which: no/){
					if($line =~ /\//){
						my @D = split(/\//, $line);
						my $nD = @D;
						if($bin eq 'blat2hints'){
							$D[$nD - 1] =~ s/\.pl//;
							if($D[$nD - 1] eq $bin){
								$hash->{$bin} = $line;
							}
						}
						else{
							if($D[$nD - 1] eq $bin){
								$hash->{$bin} = $line;
							}
						}
					}
					else{
						$hash->{$bin} = $line;
					}
				}
			}
			close $fh;
			
			system("rm $tmp");
		}
	}
	
	foreach my $bin (@{$Bin}){
		if($hash->{$bin} && -e $hash->{$bin}){
			unless($pipeline){
				if($bin !~ /interpro/){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				elsif($bin =~ /interpro/){
					my $testcmd = "$hash->{$bin} --version > $tmp";
					system($testcmd);
					
					my $iprver;
					open(my $fh, "<", $tmp);
					while(my $line = <$fh>){
						$line =~ s/\n//;
						$line =~ s/\r//;
						
						if($line && $line =~ /InterProScan version/i){
							$line =~ s/InterProScan version//;
							$line =~ s/\s//g;
							my @tmp2 = split(/\-/, $line);
							if($tmp2[0] =~ /5\./){
								$iprver = $tmp2[0];
							}
						}
					}
					close $fh;
					
					system("rm $tmp");
					
					if(! $iprver || $iprver !~ /5\./){
						print " NOT found [$bin], please check PATH\n";
						$hash->{err} += 1;
					}
					elsif($iprver =~ /5\./){
						print " [$bin] = [$hash->{$bin}] <OK> (version $iprver)\n";
					}
				}
			}
		}
		else{
			print " NOT found [$bin], please check PATH\n";
			$hash->{err} += 1;
		}
	}
}

return $hash;
}


#----------------------------------------------------------
sub Check_script_permission{
my $path = shift;
my $HOME = shift;

my $tmp = "$HOME/__tmp_cnDB";
system("ls -all $path > $tmp");
system("ls -all $path/scripts >> $tmp");

my $judge = 0;
unless(-e $tmp){
	print "! error : you don't have write permission in the current directory ...\n";
	$judge++;
}
else{
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		my @A = split(/\s/, $line);
		my $n = @A;
		my $permission = $A[0];
		my $file = $A[$n - 1];
		
		if($permission =~ /d/){
			next;
		}
		elsif($file =~ /\.pl/ || $file =~ /\.pm/ || $file =~ /construct_corenetDB/){
			if(-e "$path/$file"){
				$file = "$path/$file";
			}
			elsif(-e "$path/scripts/$file"){
				$file = "$path/scripts/$file";
			}
			
			if($permission !~ /-..x....../){
				print "! error : change file permissions to executable : [$file ($permission)] ...\n";
				$judge++;
			}
		}
	}
	close $fh;
}

if(-e $tmp){
	system("rm $tmp");
}

return $judge;
}


#-------------------------------------------------------------------------------
sub Read_aliaslist{
my $file = shift;

print "\n! reading [$file] ...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	elsif($line =~ /prefix/i && $line =~ /seqID/i){
		next;
	}
	my @A = split(/,/, $line);
	
	if($A[0] && $A[1] && $A[0] ne $A[1]){
		if($A[0] =~ /\.fa/ || $A[1] =~ /\.fa/){
			if(! $hash->{fasta0} && ! $hash->{fasta1}){
				$hash->{fasta0} = $A[0];
				$hash->{fasta1} = $A[1];
				
				$A[0] =~ s/\.fasta//;
				$A[1] =~ s/\.fasta//;
				$A[0] =~ s/\.fa//;
				$A[1] =~ s/\.fa//;
				$hash->{prefix0} = $A[0];
				$hash->{prefix1} = $A[1];
				print " $A[0] -> $A[1] (fasta)\n";
			}
		}
		else{
			if(! $hash->{f}{$A[0]} && ! $hash->{r}{$A[1]}){
				$hash->{f}{$A[0]} = $A[1];
				$hash->{r}{$A[1]} = $A[0];
				print " $A[0] -> $A[1]\n";
			}
			elsif($hash->{f}{$A[0]}){
				print "! duplicated ID alias for [$A[0]]\n";
				$hash->{err} = 1;
				last;
			}
			elsif($hash->{r}{$A[1]}){
				print "! duplicated ID alias for [$A[1]]\n";
				$hash->{err} = 1;
				last;
			}
		}
	}
}
close $fh;

return $hash;
}


#-------------------------------------------------------------------------------
sub Check_IDalias_fasta{
my $file = shift;
my $halias = shift;
my $str = shift;

print "! reading $str refseq [$file]...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
my $cnt = 0;
my $ID;
my $seq;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	
	my @A = split(/\t/, $line);
	if($line =~ /\>/){
		if($seq){
			if($hash->{$ID}){
				print "! duplicated seq ID : [$ID]\n";
			}
			elsif(! $halias->{$ID}){
				print "! missing ID alias for [$ID]\n";
				$hash->{err} += 1;
			}
			else{
				my $len = length($seq);
				$hash->{$ID}{len} = $len;
			}
		}
		
		$ID = $line;
		$ID =~ s/\>//;
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		$seq = "";
		$cnt++;
	}
	else{
		$line =~ s/\.//g;
		if($line){
			$seq .= $line;
		}
	}
}
close $fh;

if($seq){
	if($hash->{$ID}){
		print "! duplicated seq ID : [$ID]\n";
	}
	elsif(! $halias->{$ID}){
		print "! missing ID alias for [$ID]\n";
		$hash->{err} += 1;
	}
	else{
		my $len = length($seq);
		$hash->{$ID}{len} = $len;
	}
}

print " - [$cnt] sequence ID\n";

return $hash;
}


#-------------------------------------------------------------------------------
sub Revise_Psl{
my $file = shift;
my $halias = shift;
my $prefix_prev = shift;
my $prefix_new = shift;
my $qpref = shift;

open(my $fh, "<", $file) or die;
my $hash = {};
my $cnt = 0;
my $cntr = 0;
my $ID;
my $seq;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	my @A = split(/\t/, $line);
	if(! $halias->{$A[13]}){
		print "! missing ID alias for [$A[13]]\n";
		$hash->{err} += 1;
		last;
	}
	else{
		$A[13] = $halias->{$A[13]};
		$cnt++;
	}
	
	if($qpref eq $prefix_prev){
		if(! $halias->{$A[9]}){
			print "! missing ID alias for [$A[9]]\n";
			$hash->{err} += 1;
			last;
		}
		else{
			$A[9] = $halias->{$A[9]};
			$cntr++;
		}
	}
	
	$hash->{lines} .= join("\t", @A)."\n";
}
close $fh;

if($qpref eq $prefix_prev){
	print "! [$cnt / $cntr] lines updated in [$file] (*self alignment)\n";
}
else{
	print "! [$cnt] lines updated in [$file]\n";
}

my $rfile = $file;
if($file =~ /\//){
	my @D = split(/\//, $file);
	my $nD = @D;
	$rfile = pop(@D);
	
	if($rfile =~ /$prefix_prev/){
		$rfile =~ s/\.psl//;
		$rfile =~ s/$prefix_prev/$prefix_new/g;
		$rfile .= "_updated.psl";
	}
	else{
		$rfile =~ s/\.psl//;
		$rfile .= $prefix_new."_updated.psl";
	}
	$rfile = join("/", @D)."/".$rfile;
}
else{
	if($rfile =~ /$prefix_prev/){
		$rfile =~ s/\.psl//;
		$rfile =~ s/$prefix_prev/$prefix_new/g;
		$rfile .= "_updated.psl";
	}
	else{
		$rfile =~ s/\.psl//;
		$rfile .= $prefix_new."_updated.psl";
	}
}
#print "! update [$file] > [$rfile]\n";

$hash->{updated_psl} = $rfile;

return $hash;
}


#-------------------------------------------------------------------------------
sub Check_IDalias_gff{
my $file = shift;
my $halias = shift;
my $str = shift;

print "! reading $str Gff [$file]...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
my $cnt = 0;
my $ID;
my $seq;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	unless($line){
		next;
	}
	my @CHAR = split(//, $line);
	if($CHAR[0] eq '#'){
		next;
	}
	
	my @A = split(/\t/, $line);
	if(! $halias->{$A[0]}){
		print "! missing ID alias for [$A[0]]\n";
		$hash->{err} += 1;
		last;
	}
	$cnt++;
}
close $fh;

return $hash;
}


#-------------------------------------------------------------------------------
sub ChecksvHeader{
my $file = shift;
my $hash = shift;

#print " reading [$file]...\n";
if(-e $file){
	open(my $fh, "<", $file) or die;
	my $cnt = 0;
	my $neighbor_tlen = "null";
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		unless($line){
			next;
		}
		if($cnt == 0){
			$hash->{header} = $line;
			
			my @A = split(/\t/, $line);
			foreach my $val (@A){
				if($val =~ /\(/ && $val =~ /bp\)/){
					my @tmp0 = split(/\(/, $val);
					if($tmp0[1]){
						my @tmp1 = split(/\)/, $tmp0[1]);
						if($tmp1[0]){
							$tmp1[0] =~ s/bp//;
							$tmp1[0] =~ s/\s//g;
							if($tmp1[0] =~ /\d/ && $tmp1[0] !~ /\D/){
								$neighbor_tlen = $tmp1[0];
								$hash->{neighbor_tlen}{$neighbor_tlen} += 1;
							}
						}
					}
				}
			}
			last;
		}
		$cnt++;
	}
	close $fh;
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Prefix_Gff{
my $file = shift;

my @PRF = split(/\//, $file);
my $num_PRF = @PRF;
my $prefix = $PRF[$num_PRF - 1];
$prefix =~ s/\.gff3//;
$prefix =~ s/\.gff//;

return $prefix;
}


#-------------------------------------------------------------------------------
sub Prefix_fasta{
my $file = shift;

my @PRF = split(/\//, $file);
my $num_PRF = @PRF;
my $prefix = $PRF[$num_PRF - 1];
$prefix =~ s/\.fasta//;
$prefix =~ s/\.fa//;

return $prefix;
}


#-------------------------------------------------------------------------------
sub Delete_gabbage{
my $str = shift;

my @F = glob("$str");
if(@F){
	system("rm $str");
}

}


#-------------------------------------------------------------------------------
sub SweepFiles{
my $file = shift;

for(my $r = 0; $r <= 3; $r++){
	my @F;
	$F[0] = "./round_$r/".$file;
	if($file =~ /\.fa/){
		$F[1] = "./round_$r/blast_BDH/*.fasta.p*";
		$F[2] = "./round_$r/blast_nBDH/*.fasta.p*";
	}
	
	foreach my $target (@F){
		my @T = glob("$target");
		if(@T){
			foreach my $each_file (@T){
				if($each_file !~ /rev_/ && $each_file !~ /summary/ && $each_file !~ /specified/ && $each_file !~ /predicted/ && $each_file !~ /BDconfidenthit/ && $each_file !~ /bP_db/){
					my @tmp = split(/\//, $each_file);
					my $ntmp = @tmp;
					if($tmp[$ntmp - 1] =~ /\.tsv/ || $tmp[$ntmp - 1] =~ /\.csv/ || $tmp[$ntmp - 1] =~ /\.psl/ || $tmp[$ntmp - 1] =~ /\.fa/){
						if(-e $each_file){
							system("rm $each_file");
						}
					}
				}
			}
		}
	}
}

}

1
