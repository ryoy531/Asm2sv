#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;

my $bin_matcher = shift;
my $aseq = shift;
my $bseq = shift;
my $rfile = shift;
my $afile = shift;
my $limit_len = shift;

my $err = 0;
if(! $bin_matcher || ($bin_matcher !~ /singularity,exec/ && ! -e $bin_matcher) ){
	$err++;
}
if(! $aseq || ! -e $aseq){
	$err++;
}
if(! $bseq || ! -e $bseq){
	$err++;
}
if(! $rfile){
	$err++;
}
if(! $afile){
	$err++;
}
if($err > 0){
	exit(1);
}
if(! defined $limit_len){
	$limit_len = 100;
}

if($bin_matcher && $bin_matcher =~ /singularity,exec/){
	$bin_matcher =~ s/,/ /g;
}

my $alen = Len_fasta($aseq);
my $blen = Len_fasta($bseq);
if($alen < $limit_len || $blen < $limit_len){
	open(my $rfh, ">", $afile);
	print $rfh "null";
	close $rfh;
}
else{
	print "\n#============================================================\n";
	print "! $alen bp | $blen bp\n";
	
#	my $cmd = "$bin_matcher -asequence $aseq -bsequence $bseq -outfile $rfile > /dev/null 2>&1";
	my $cmd = "$bin_matcher -asequence $aseq -bsequence $bseq -outfile $rfile";
	if(system($cmd) != 0){
		print "! matcher failed | cmd=[$cmd] | $aseq vs $bseq\n";
	#	Rm($aseq);
	#	Rm($bseq);
		die;
	}
	
	Judge_alignment($rfile, $afile, $alen, $blen);
}

END:{
	my $end = 1;
}


############################################################
#-----------------------------------------------------------
sub Judge_alignment{
my $file = shift;
my $afile = shift;
my $alen = shift;
my $blen = shift;

if($file && -e $file){
	open(my $fh, "<", $file);
	my $sw0 = 0;
	my $sw1 = 0;
	my $cnt = 0;
	my @PosA;
	my @PosB;
	my $seqA;
	my $seqB;
	my $aln = "";
	my $tmpl = "";
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($sw1 == 0){
			if($line){
				$tmpl .= $line."\n";
				
				if($sw0 == 0 && $line =~ /Score/){
					$sw0 = 1;
				}
				if($sw0 == 1 && $line =~ /=======================================/){
					$sw1 = 1;
				}
			}
		}
		elsif($sw1 == 1){
			#
			#	               10        20        30        40        50
			#	  aseq CACAAAGCTAACAAATTCCCTAGAAGAGGGTGCATAAAACTCCAACCTGT
			#	       ::::::::::::::::::::::::::::::::::::::::::::::::::
			#	  bseq CACAAAGCTAACAAATTCCCTAGAAGAGGGTGCATAAAACTCCAACCTGT
			#	               10        20        30        40        50
			#
			#	            51500     51510     51520     51530     51540
			#	  aseq TGTATAAATAATTTTGACTTTTTCAGTTTCTTATTTTGTCTTTTCTACCT
			#	                                   :::                   
			#	  bseq ----------------------------TCT-------------------
			#	                                                         
			#
			#	            17510     17520     17530     17540     17550
			#	  aseq AGTGGAGTTGTTTCTCCTTACCCCCTCTACCAAACACACCATTAAATAAA
			#	       ::::::::::::::::::::::::::::::::::::::::::::::::::
			#	  bseq AGTGGAGTTGTTTCTCCTTACCCCCTCTACCAAACACACCATTAAATAAA
			#	            17510     17520     17530     17540     17550
			
			$tmpl .= $line."\n";
			
			if($line =~ /\#---------------------------------------/){
				last;
			}
			else{
				if($cnt % 6 == 1){
					my @Vals = split(/\s/, $line);
					foreach my $val (@Vals){
						if(defined $val && $val =~ /\d/){
#							print "A | $val\n";
							push(@PosA, $val);
						}
					}
				}
				elsif($cnt % 6 == 2){
					if($line !~ /aseq /){
						print "! format error at line $cnt\n! expected aseq but $line\n";
						die;
					}
					$line =~ s/\s//g;
					$line =~ s/-/N/g;
					$line =~ s/aseq//g;
					$seqA .= $line;
				}
				elsif($cnt % 6 == 3){
					$line =~ s/\s//g;
					$aln .= $line;
				}
				elsif($cnt % 6 == 4){
					if($line !~ /bseq /){
						print "! format error at line $cnt\n! expected bseq but $line\n";
						die;
					}
					$line =~ s/\s//g;
					$line =~ s/-/N/g;
					$line =~ s/bseq//g;
					$seqB .= $line;
				}
				elsif($cnt % 6 == 5){
					my @Vals = split(/\s/, $line);
					foreach my $val (@Vals){
						if(defined $val && $val =~ /\d/){
#							print "B | $val\n";
							push(@PosB, $val);
						}
					}
				}
				$cnt++;
			}
		}
	}
	close $fh;
	
	my $ans = "null";
	my $len_match = length($aln);
	if($len_match > 0){
		my $nA = @PosA;
		my $nB = @PosB;
		my $lenA = length($seqA);
		my $lenB = length($seqB);
		my $ratioA = $len_match / $alen;
		my $ratioB = $len_match / $blen;
		
		my $woN_seqA = $seqA;
		my $woN_seqB = $seqB;
		$woN_seqA =~ s/N//g;
		$woN_seqB =~ s/N//g;
		my $woN_lenA = length($woN_seqA);
		my $woN_lenB = length($woN_seqB);
		
		if(@PosA){
			@PosA = sort{$a <=> $b} @PosA;
		}
		if(@PosB){
			@PosB = sort{$a <=> $b} @PosB;
		}
		
		print "$PosA[0] - $PosA[$nA - 1]\n";
		print "$PosB[0] - $PosB[$nB - 1]\n";
		print "A = $lenA ($ratioA) | woN = $woN_lenA\n";
		print "B = $lenB ($ratioB) | woN = $woN_lenB\n";
#		print "\n>A\n$seqA\n>B\n$seqB\n";
		print "\n$tmpl\n";
		
		if($ratioA > 0.9 && $ratioB > 0.9){
			$ans = $seqA;
			if($woN_lenB > $woN_lenA){
				$ans = $seqB;
			}
		}
	}
	else{
		print "! no aligment match\n";
		print "$tmpl\n";
	}
	
	open(my $rfh, ">", $afile);
	print $rfh $ans;
	close $rfh;
}
else{
	print "! missing [$file]...\n";
}

}


#-----------------------------------------------------------
sub Len_fasta{
my $file = shift;

if($file && -e $file){
	open(my $fh, "<", $file);
	my $seq = "";
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line){
			if($line =~ /\>/){
				next;
			}
			else{
				$line =~ s/\*//g;
				$seq .= $line;
			}
		}
	}
	close $fh;
	
	my $len = length($seq);
	return $len;
}
else{
	return 0;
}

}


#-----------------------------------------------------------
sub Rm{
my $file = shift;

if($file && -e $file){
	system("rm $file");
}

}

