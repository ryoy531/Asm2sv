#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use Getopt::Long;
#use File::HomeDir;
use lib "$FindBin::Bin";
use Personal_asm2sv;
use Personal_settings;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "defineSVregion.pl version 1.00\n";
$version .= "last update: [2026\/10\/17]\n";
$version .= "copyright: ryoichi yano\n";

#print $version;

#-------------------------------------------------------------------------------

#---------------------------------------------------------//
my $help_command =<<"EOS";
Basic usage: 
  /path/to/defineSVregion.pl -a [minimap2 path] -m [matcher path] -l [data list] -i [infile] -p [prefix] -s [flanking span range] -n [bp step] -r [ratio threshold] -k [SV length threshold] -x [SV division threshold] -z [SV merge threshold]

--matcher or -m       : full path of singularity path of matcher
--aligner or -a       : full path of singularity path of minimap2
--list or -l          : data list
--infile or -i        : input file (output of prisearch-SV.pl)
--output or -o        : output file (optional)
--prefix or -p        : prefix of target SV
--span or -s          : length of flanking region to be assessed (sliding window)
--nstep or -n         : bp step of sliding window
--r or -r             : ratio threshold of [length(ALT) / length(REF)] (1st screen)
--k or -k             : length threshold of [abs(length(REF) - length(ALT))] (1st screen)
--x or -x             : length threshold to divide a large and complex SV into multiple entries
--z or -z             : ratio threshold for [abs(length(SV1) - length(SV2)) / length(SV1 or SV2)] to merge similar SV
--help or -h          : display usage
EOS

#---------------------------------------------------------//
my $script_path = $FindBin::Bin;
my $wpath = getcwd();
my $bin_varcomb = $script_path."/sub_varcomb.pl";

#---------------------------------------------------------//
#gettin parameters from command line
my $bin_matcher;
my $bin_minimap2;
my $bin_clustalw;
my $datalist;
my $infile;
my $rfile;
my $sfile;
my $rfasta;
my $prefix;
my $flspan;
my $nstep;
my $th_ratiosv;
my $th_intrasep;
my $th_sep0;
my $th_addsv;
my $th_subsepr;
my $use_rvaln;
my $tmpdir = "_tmp";
my $help;
my $debug;
my $policy_findqpos = 'homologous_block';
#my $policy_findqpos = 'distinguish_direction';

GetOptions('--list=s' => \$datalist, '--infile=s' => \$infile, '--prefix=s' => \$prefix, '--span=i' => \$flspan, '--nstep=i' => \$nstep, '--r=s' => \$th_ratiosv, '--k=i' => \$th_intrasep, '--x=i' => \$th_addsv, '--v=i' => \$th_sep0, '--z=s' => \$th_subsepr, '--m=s' => \$bin_matcher, '--a=s' => \$bin_minimap2, '--w=s' => \$bin_clustalw, '--help' => \$help, '--debug' => \$debug);

my $status = "OK";
if(! $bin_matcher || ($bin_matcher !~ /singularity,exec/ && ! -e $bin_matcher) ){
	print "! missing --matcher path\n";
	$status = "missing";
}
if(! $bin_minimap2 || ($bin_minimap2 !~ /singularity,exec/ && ! -e $bin_minimap2) ){
	print "! missing --minimap2 path\n";
	$status = "missing";
}
if(! $bin_clustalw || ($bin_clustalw !~ /singularity,exec/ && ! -e $bin_clustalw) ){
	print "! missing --clustalw path\n";
	$status = "missing";
}
if(! $datalist || ! -e $datalist){
	print "! missing --list\n";
	$status = "missing";
}
if(! $infile || ! -e $infile){
	print "! missing --infile\n";
	$status = "missing";
}
if(! $flspan || $flspan =~ /\D/ || $flspan !~ /\d/){
	print "! missing --span\n";
	$status = "missing";
}
if(! $nstep || $nstep =~ /\D/ || $nstep !~ /\d/){
	print "! missing --nstep\n";
	$status = "missing";
}
if(! $th_ratiosv || $th_ratiosv !~ /\d/){
	print "! missing --r\n";
	$status = "missing";
}
elsif($th_ratiosv < 1.1){
	$th_ratiosv = 1.1;
}
elsif($th_ratiosv > 5){
	$th_ratiosv = 5;
}
if(! $th_intrasep || $th_intrasep =~ /\D/ || $th_intrasep !~ /\d/){
	print "! missing --k\n";
	$status = "missing";
}
elsif($th_intrasep < 10){
	$th_intrasep = 10;
}
elsif($th_intrasep > 100000){
	$th_intrasep = 100000;
}
if(! $th_sep0 || $th_sep0 =~ /\D/ || $th_sep0 !~ /\d/){
	$th_sep0 = 2000;
}
elsif($th_sep0 < 1000){
	$th_sep0 = 1000;
}
elsif($th_sep0 > 10000){
	$th_sep0 = 10000;
}
if(! $th_addsv || $th_addsv =~ /\D/ || $th_addsv !~ /\d/){
	print "! missing --x\n";
	$status = "missing";
}
elsif($th_addsv < 1000){
	$th_addsv = 1000;
}
elsif($th_addsv > 10000){
	$th_addsv = 10000;
}
if(! $th_subsepr || $th_subsepr !~ /\d/){
	print "! missing --z\n";
	$status = "missing";
}
elsif($th_subsepr < 0.001){
	$th_subsepr = 0.001;
}
elsif($th_subsepr > 0.9){
	$th_subsepr = 0.9;
}
if($status eq 'missing' || defined $help){
	print "\n$help_command";
	goto END;
}

$bin_clustalw =~ s/,/ /g;
$bin_minimap2 =~ s/,/ /g;

if(! $prefix){
	$prefix = $infile;
	$prefix =~ s/_cand_//;
	$prefix =~ s/\.tsv//;
}

my $log = "\n";
$log .= "! input data                          : [$infile]\n";
$log .= "! prefix                              : [$prefix]\n";
$log .= "! threshold to revise svpos0/1        : [$th_sep0] bp (initial step)\n";
$log .= "! threshold to divide large SV entry  : [$th_addsv] bp (initial step)\n";
$log .= "! ratio threshold for SV pick up      : [$th_ratiosv] (each genome)\n";
$log .= "! threshold for SV pick up            : [$th_intrasep] bp (each genome)\n";
$log .= "! ratio threshold to merge similar SV : [$th_subsepr] (merge step)\n";
$log .= "! conserved flanking seq length       : [$flspan] bp (1)\n";
$log .= "! sliding window to search (1)        : [$nstep] bp\n";

print $log,"\n";

#---------------------------------------------------------------//

my ($AoData, $hq2fa, $err_list) = Read_datalist_rev($datalist);
if($err_list){
	print "\n! format error of the input list...\n";
	goto END;
}

unless(-d $tmpdir){
	system("mkdir $tmpdir");
}

my $hdata = Read_data($infile, "false", $policy_findqpos);
if(! $hdata->{DS} || ! $hdata->{QG} || ! defined $hdata->{svpos0} || ! defined $hdata->{svpos1}){
	print "! no data found, abort script...\n";
	goto END;
}

my $dbgenome = $hdata->{dbgenome};
my $DS = $hdata->{DS};
my $QG = $hdata->{QG};
my $num_ds = @{$DS};
print " -> [$num_ds] seqid of base genome\n";
my $num_qg = @{$QG};
print " -> [$num_qg] target genomes including base\n";

my $pcnt_th = 95;
my $num_th = 1;
my $debug_str = "";

foreach my $dbseqid (@{$DS}){
	print "\n#====================================================================\n";
	$hdata = Look_insideSV($hdata, $dbseqid, $th_sep0, $flspan);
	print "! scanning [$dbseqid] [$hdata->{pos0}{$dbseqid} - $hdata->{svpos0} ~ $hdata->{svpos1} - $hdata->{pos1}{$dbseqid}], avr num hit = [$hdata->{avr_nhit}{$dbseqid}] ...\n";
	
	my $err = 0;
	my @C3P0;
	my @C3P1;
	my @C5P0;
	my @C5P1;
	my $AoC = [];
	my $rl3 = "";
	my $rl5 = "";
	my $thrs = [];
	my $mode_str = "";
	for(my $t = 0; $t < 2; $t++){
		if($t == 0){
			$use_rvaln = "false";
			$mode_str = " F ";
		}
		elsif($t == 1){
			$use_rvaln = "true";
			$mode_str = "F+R";
		}
		
		my $hdata_tmp = Read_data($infile, $use_rvaln, $policy_findqpos);
		$hdata_tmp->{svpos0} = $hdata->{svpos0};
		$hdata_tmp->{svpos1} = $hdata->{svpos1};
		my $thr = threads->new(\&Find_boundary, $hdata_tmp, $dbseqid, $flspan, $nstep, $mode_str, $t);
		push(@{$thrs}, $thr);
	}
	foreach my $thr (@{$thrs}){
		my $rh = $thr->join();
		if($rh->{ANS}[1] == 0){
			push(@{$AoC}, $rh->{ANS});
		}
		if($rh->{rl3}){
			$rl3 .= $rh->{rl3};
		}
		if($rh->{rl5}){
			$rl5 .= $rh->{rl5};
		}
	}
	
	@{$AoC} = sort {$a->[0] <=> $b->[0]} @{$AoC};
	my $num_cand = @{$AoC};
	
	if($num_cand == 0){
		my $num = 0;
		my $dst = "$tmpdir/$infile.fail".$num;
		while(-e $dst){
			$num++;
			$dst = "$tmpdir/$infile.fail".$num;
			if(! -e $dst){
				last;
			}
		}
		system("cp $infile $dst");
		system("rm $infile");
		goto END;
	}
	elsif($num_cand == 1){
		($C3P0[0], $C3P1[0], $C5P0[0], $C5P1[0]) = ($AoC->[0][2], $AoC->[0][3], $AoC->[0][4], $AoC->[0][5]);
	}
	elsif($num_cand == 2){
		if($AoC->[1][3] - $AoC->[0][3] > $th_addsv){
			($C3P0[0], $C3P1[0]) = ($AoC->[1][2], $AoC->[1][3]);
			
			# additional entry at 3'-end
#			($C3P0[1], $C3P1[1]) = ($AoC->[0][2], $AoC->[0][3]);
#			($C5P0[1], $C5P1[1]) = ($AoC->[1][3] - 1, $AoC->[1][3] - 1);
			my $Aosub = Revpos($AoC->[0][3], $AoC->[1][3] - 1, $rl3, $rl5, $th_addsv);
			my $nsub = 1;
			foreach my $subSV (@{$Aosub}){
				($C3P0[$nsub], $C3P1[$nsub]) = ($subSV->[0], $subSV->[0]);
				($C5P0[$nsub], $C5P1[$nsub]) = ($subSV->[1], $subSV->[1]);
				$nsub++;
			}
		}
		elsif($AoC->[1][3] > $AoC->[0][3]){
			($C3P0[0], $C3P1[0]) = ($AoC->[1][2], $AoC->[1][3]);
		}
		else{
			($C3P0[0], $C3P1[0]) = ($AoC->[0][2], $AoC->[0][3]);
		}
		
		if($AoC->[0][4] - $AoC->[1][4] > $th_addsv){
			($C5P0[0], $C5P1[0]) = ($AoC->[1][4], $AoC->[1][5]);
			
			# additional entry at 5'-end
			($C3P0[1], $C3P1[1]) = ($AoC->[1][4] + 1, $AoC->[1][4] + 1);
			($C5P0[1], $C5P1[1]) = ($AoC->[0][4], $AoC->[0][5]);
		}
		elsif($AoC->[1][4] < $AoC->[0][4]){
			($C5P0[0], $C5P1[0]) = ($AoC->[1][4], $AoC->[1][5]);
		}
		else{
			($C5P0[0], $C5P1[0]) = ($AoC->[0][4], $AoC->[0][5]);
		}
	}
	
	$num_cand = @C3P0;
	if($num_cand > 1){
		print "! divided into [$num_cand] SV entries\n";
	}
	else{
		print "! found [$num_cand] SV entry\n";
	}
	
	my $haln = $hdata->{aln};
	my $hqpos = $hdata->{hqpos};
	my $hitposinfo = "qgenome\tbase seqID\tlast alignment (aln)\taln direction\tstart or end\tbase position\tqgenome position\tentry\n";
	
	for(my $t = 0; $t < $num_cand; $t++){
		my ($c3p0, $c3p1, $c5p0, $c5p1) = ($C3P0[$t], $C3P1[$t], $C5P0[$t], $C5P1[$t]);
		my $svlen0 = $c5p0 - $c3p1 - 1;
		print "\n#--------------------------------------------------------\n";
		print "! entry [$t] | [$dbseqid] [$c3p0]-conserved-[$c3p1] ~(target $svlen0 bp)~ [$c5p0]-conserved-[$c5p1]\n";
		
		my $dbfasta0 = $AoData->[0]{dbfasta};
		my $dbprefix = Personal_settings::Prefix($AoData->[0]{dbfasta});
		if(! -e $dbfasta0){
			print "! error : unable to find base fasta [$AoData->[0]{dbfasta}]...\n";
			die;
		}
		my $hdbseq = Read_fasta_as_hash($dbfasta0);
		if(! $hdbseq->{$dbseqid}{seq}){
			print "! error : unable to find query seq for [$dbseqid]...\n";
			die;
		}
		my $dbsvseq = substr($hdbseq->{$dbseqid}{seq}, $c3p1, $c5p0 - $c3p1 - 1);
		
		my $hsvgrp = {};
		my $hsubvars = {};
		my $AoSV0 = [];
		my $sv3pos = $c3p1 + 1;
		my $sv5pos = $c5p0 - 1;
		my $tagid = $dbprefix."_".$dbseqid."_".$sv3pos."-".$sv5pos;
		my $tmpl = "$dbprefix\t$dbseqid\t$sv3pos\t$sv5pos\t0\t0\tREF\t100\t$dbsvseq\t".length($dbsvseq);
		my @HQI0 = split(/\t/, $tmpl);
		$hsvgrp->{0}{data} .= join("\t", @HQI0)."\n";
		
		my $numvar = 1;
		$hsubvars->{$dbsvseq}{n} = $numvar;
		$hsubvars->{$dbsvseq}{cnt} = 1;
		
		my $hnrseq = {};
		$hnrseq->{$dbsvseq} = 1;
		
		my $hnrsvlen = {};
		$hnrsvlen->{$svlen0} = 1;
		
		print "! entry [$t] | finding SV region...\n";
		my @PV;
		my $num_match = 0;
		my $num_allalt = 0;
		my $num_nomatch = 0;
		foreach my $qgenome (@{$QG}){
			my $alnhit = 0;
			for(my $j = $sv3pos; $j <= $sv5pos; $j++){
				if($haln->{$dbseqid}{$qgenome}{$j} && $haln->{$dbseqid}{$qgenome}{$j} == 1){
					$alnhit += 1;
				}
#				elsif($haln->{$dbseqid}{$qgenome}{$j} && $haln->{$dbseqid}{$qgenome}{$j} > 1){
#					$alnhit -= 1;
#				}
			}
			if($alnhit == 0){
				$num_nomatch++;
				next;
			}
			my $pcnt_aln = $alnhit / $svlen0 * 100;
			my $pcnt_str = sprintf("%.1f", $pcnt_aln);
			push(@PV, $pcnt_str);
			
			my ($each_hitinfo, $each_printinfo, $hitpos_info_each) = Find_qpos($infile, $qgenome, $dbseqid, $c3p1, $c5p0, $haln->{$dbseqid}{$qgenome}, $th_ratiosv, $th_intrasep, $svlen0, $pcnt_aln, $pcnt_str, $policy_findqpos);
			my @HQI = split(/\t/, $each_hitinfo);
			$hitposinfo .= $hitpos_info_each."\t".$t;		# $hitpos_info .= "$qgenome\t$dbseqid\t$qpos0 - $qpos1 / $dbpos0 - $dbpos1\t$A[$nA - 1]\tstart\t$pos0\t$hitpos0\n";
			push(@HQI, $pcnt_aln);							# $r = "$qgenome\t$qseqid\t$hitpos0\t$hitpos1\t$largest_del\t$largest_ins\t$judge_svsep";
			
			if($pcnt_aln >= 99){
				$num_match++;
			}
			
			my $qsvseq = "NA";
			my $qsvseqlen = 0;
			if($dbprefix ne $qgenome){
				if(! $hq2fa->{$qgenome} || ! -e $hq2fa->{$qgenome}){
					print "! error : unable to find query fasta [$hq2fa->{$qgenome}]...\n";
					die;
				}
				my $hqseq = Read_fasta_as_hash($hq2fa->{$qgenome});
				if(! $hqseq->{$HQI[1]}{seq}){
					print "! error : unable to find query seq for [$HQI[1]]...\n";
					die;
				}
				$qsvseq = substr($hqseq->{$HQI[1]}{seq}, $HQI[2] - 1, $HQI[3] - $HQI[2] + 1);
				$qsvseqlen = length($qsvseq);
				
				if($qsvseq =~ /N/i){
					my $qsvseq_woN = $qsvseq;
					$qsvseq_woN =~ s/N//gi;
					my $qsvseqlen_woN = length($qsvseq_woN);
					if($qsvseqlen_woN / $qsvseqlen < 0.9){
						print "     skip [$qgenome] as ratio of 'NNN' >= 0.1 | $qsvseqlen_woN / $qsvseqlen\n";
						next;
					}
				}
			}
			
			push(@HQI, $qsvseq);
			push(@HQI, $qsvseqlen);
			print $each_printinfo;
			
			if(! $hsubvars->{$qsvseq}{n}){
				$numvar++;
				$hsubvars->{$qsvseq}{n} = $numvar;
			}
			$hsubvars->{$qsvseq}{cnt} += 1;
			
			if(! $hnrseq->{$qsvseq}){
				if($HQI[6] eq 'REF'){
					$hsvgrp->{0}{data} .= join("\t", @HQI)."\n";
				}
				elsif($HQI[6] =~ /SV/){
					push(@{$AoSV0}, \@HQI);
					$num_allalt++;
				}
			}
		}
		
#		if($num_nomatch > 0){
#			print "! entry [$t] | skip this entry as [$num_nomatch] sample without alignment hit at boundary...\n";
#			next;
#		}
		
		print "! entry [$t] | secondary SV classifying...\n";
		$hsvgrp = Sort_classify_SV($hsvgrp, $AoSV0, $th_ratiosv, $th_subsepr);
		my @GRP = keys(%{$hsvgrp});
		@GRP = sort {$a <=> $b} @GRP;
		my $num_svgrp = @GRP;
		print " -> [$num_svgrp] groups including REF\n";
		
		print "! entry [$t] | trying to merge similar SV...\n";
		my $rsv = "";
		foreach my $i (@GRP){
			if($i == 0){
				next;
			}
			$rsv .= MergeSVdups($bin_varcomb, $bin_matcher, $tmpdir, $hsvgrp->{$i}{data}, $hsubvars, $num_allalt, $svlen0, $i, $tagid, $prefix);
		}
		
		print "! entry [$t] | multiple alignment to clip conserved sequences...\n";
		my $RSVL = Sort_by_SVlength($rsv);
		my ($judge_rev, $sv3pos_tmp, $sv5pos_tmp, $dbsvseq_tmp, $RSVL_tmp) = Multialign_and_clip($bin_varcomb, $bin_clustalw, $tmpdir, $sv3pos, $sv5pos, $dbsvseq, $RSVL, $tagid, $th_intrasep, 10);
		if($judge_rev eq 'true'){
			$sv3pos = $sv3pos_tmp;
			$sv5pos = $sv5pos_tmp;
			$svlen0 = $sv5pos - $sv3pos + 1;
			$dbsvseq = substr($hdbseq->{$dbseqid}{seq}, $sv3pos - 1, $sv5pos - $sv3pos + 1);
			if($dbsvseq ne $dbsvseq_tmp){
				print "! error : unmatched sequence...\n";
				my $tmpseq0 = substr($dbsvseq_tmp, 0, 30)."...";
				my $tmpseq1 = substr($dbsvseq, 0, 30)."...";
				print "revised seq: $tmpseq0\n";
				print "decoded seq: $tmpseq1\n";
				die;
			}
			$RSVL = $RSVL_tmp;
		}
		
		print "! entry [$t] | collecting results...\n";
		my @sortedALTs;
		my @ACs;
		my @AFs;
		my @LAs;
		my $rev_numvar = 0;
		my $hgt = {};
		my $subPSE = {};
		my $recl = "seqID (base)\tpos0 (base)\tpos1 (base)\tlength base seq\tsamples\tlength SV seq\tdiff length\talignment length\t\%alignment\tidentity\tsimilarity\tgaps\tscore\n";
		foreach my $tmp (@{$RSVL}){
			push(@ACs, $tmp->[1]);
			push(@AFs, $tmp->[2]);
			push(@sortedALTs, $tmp->[3]);
			push(@LAs, $tmp->[4]);
			$rev_numvar++;
			
			my $aseq = "./".$tmpdir."/SVr_".$prefix."_".$rev_numvar."_aseq.fasta";
			my $bseq = "./".$tmpdir."/SVr_".$prefix."_".$rev_numvar."_bseq.fasta";
			my $tmp_alnfile = "./".$tmpdir."/SVr_".$prefix."_".$rev_numvar."_aln.paf";
			
			Personal_settings::SAVE($aseq, ">aseq\n$dbsvseq", "noverb");
			Personal_settings::SAVE($bseq, ">bseq\n$tmp->[3]", "noverb");
			my $cmd_minimap2 = "$bin_minimap2 -cx asm5 $aseq $bseq > $tmp_alnfile 2> /dev/null 2>&1";
			
			my $aln_length = "-";
			my $aln_identity = "-";
			if(system($cmd_minimap2) != 0){
				print "! [$rev_numvar] : [$cmd_minimap2] failed.\n";
				
				if(-e $tmp_alnfile){
					system("rm $tmp_alnfile");
				}
				if(-e $aseq){
					system("rm $aseq");
				}
				if(-e $bseq){
					system("rm $bseq");
				}
				die;
			}
			else{
				open(my $afh, "<", $tmp_alnfile);
				$aln_length = 0;
				$aln_identity = 0;
				while(my $line = <$afh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					if($line && $line !~ /\[M\:/){
						my @A = split(/\t/, $line);
						my $nA = @A;
						if($nA >= 24){
							$aln_length += $A[10];
							$aln_identity += $A[9];
						}
					}
				}
				close $afh;
				
				if(-e $tmp_alnfile){
					system("rm $tmp_alnfile");
				}
				if(-e $aseq){
					system("rm $aseq");
				}
				if(-e $bseq){
					system("rm $bseq");
				}
			}
			
			my $aln_pcnt = "-";
			if($aln_length ne '-' && $aln_identity ne '-' && $aln_length =~ /\d/ && $aln_length > 0){
				$aln_pcnt = sprintf("%.1f", $aln_identity / $aln_length * 100);
			}
			
			my $lenAeach = length($tmp->[3]);
			my @Samples = split(/,/, $tmp->[6]);
			my $num_eachsample = @Samples;
			foreach my $sid (@Samples){
				$hgt->{$sid} = $rev_numvar;
			}
			my $difflen = abs($svlen0 - $lenAeach);
			$recl .=  $dbseqid."\t".$sv3pos."\t".$sv5pos."\t".$svlen0."\t".$tmp->[6]."\t".$lenAeach."\t".$difflen."\t".$aln_length."\t".$aln_pcnt."\t".$aln_identity."\n";
			print " - [SV.$rev_numvar] [$num_eachsample] samples | REF=[$svlen0], ALT=[$lenAeach] | alignment length=[$aln_length ($aln_pcnt \%)]\n";
		}
		
		my @GTs;
		foreach my $qgenome (@{$QG}){
			if(defined $hgt->{$qgenome}){
				push(@GTs, $hgt->{$qgenome});
			}
			else{
				push(@GTs, ".");
			}
		}
		
		if($prefix){
			$rfile = "_merged_".$prefix."_a".$t.".vcf";
			$sfile = "_stats_".$prefix."_a".$t.".tsv";
			$rfasta = "_merged_".$prefix."_a".$t.".fasta";
		}
		else{
			$rfile = "_merged_".$dbseqid."_".$c5p0."-".$c3p1."_a".$t.".vcf";
			$sfile = "_stats_".$dbseqid."_".$c5p0."-".$c3p1."_a".$t.".tsv";
			$rfasta = "_merged_".$dbseqid."_".$c5p0."-".$c3p1."_a".$t.".fasta";
		}
		
		my $vpid = $sv3pos.">".$sv5pos;
		my $vcfALT = join(",", @sortedALTs);
	#	my $vcfALT = join(",", @LAs);
		my $vcfinfo = "AC=".join(",", @ACs)."\;"."AF=".join(",", @AFs)."\;AN=".$rev_numvar;
		my $rvcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t".join("\t", @{$QG})."\n";
		$rvcf .= $dbseqid."\t".$sv3pos."\t".$vpid."\t".$dbsvseq."\t".$vcfALT."\t60\t.\t".$vcfinfo."\tGT\t".join("\t", @GTs)."\n";
		Personal_settings::SAVE($rfile, $rvcf);
		Personal_settings::SAVE($sfile, $recl, "noverb");
		
		my $each_fasta = ">REF\n".$dbsvseq."\n";
		my $ialt = 1;
		foreach my $alt (@sortedALTs){
			$each_fasta .= ">A".$ialt."\n".$alt."\n";
			$ialt++;
		}
		Personal_settings::SAVE($rfasta, $each_fasta);
	}
	
	print "\n";
	Personal_settings::ADD("hitposinfo.tsv", $hitposinfo);
}

END:{
	print "\n! End of script.\n\n";
}


######################################################################
#---------------------------------------------------------------------
sub Revpos{
my ($c3p1, $c5p0, $rl3, $rl5, $th_sep1) = @_;

my $rl = "";
if($rl3){
	$rl .= $rl3;
}
if($rl5){
	$rl .= $rl5;
}

my $hcandpos = {};
my $nr = {};
my @L = split(/\n/, $rl);
foreach my $line (@L){
	if(! $nr->{$line}){
		my @A = split(/\t/, $line);
		if($c3p1 <= $A[1] && $A[0] <= $c5p0){
			for(my $i = $A[0]; $i <= $A[1]; $i++){
				$hcandpos->{$i} = 1;
			}
		}
		$nr->{$line} = 1;
	}
}

my @P = keys(%{$hcandpos});
@P = sort {$a <=> $b} @P;
my $nP = @P;

my $AoG = [];
my $prev = 0;
for(my $i = $c3p1; $i <= $c5p0; $i++){
	if($hcandpos->{$i}){
		if(! $prev){
			$prev = $i;
		}
		else{
			if($i - $prev > $th_sep1){
				my $gaplen = $i - $prev;
				my @tmp;
				push(@tmp, $prev);
				push(@tmp, $i);
				push(@tmp, $gaplen);
				push(@{$AoG}, \@tmp);
			}
			$prev = $i;
		}
	}
}
if(@{$AoG}){
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	my $ngap = @{$AoG};
	print "! sub-SV [$c3p1 - $c5p0] with [$th_sep1] bp sep => [$ngap] additional SV | [$AoG->[0][0] - $AoG->[$ngap - 1][1]]\n";
#	foreach my $G (@{$AoG}){
#		print "   [$G->[0] - $G->[1]]\n";
#	}
}
else{
	my $gaplen = $c5p0 - $c3p1;
	my @tmp;
	push(@tmp, $c3p1);
	push(@tmp, $c5p0);
	push(@tmp, $gaplen);
	push(@{$AoG}, \@tmp);
}

return $AoG;
}


#---------------------------------------------------------------------
sub Look_insideSV{
my ($hdata, $dbseqid, $th_sep0, $flspan) = @_;

my $dbgenome = $hdata->{dbgenome};
my $DS = $hdata->{DS};
my $QG = $hdata->{QG};
my $num_ds = @{$DS};
my $num_qg = @{$QG};
my $haln = $hdata->{aln};
my $hqpos = $hdata->{hqpos};

my ($err, $c3p0, $c3p1, $c5p0, $c5p1) = (0, 0, 0, 0, 0);

print "! analyzing inside [$hdata->{svpos0} ~ $hdata->{svpos1}]\n";
my $revpos = 0;
for(my $ex = 0; $ex < 5; $ex++){
	my $extend_region = $ex * $flspan;
	
	my @ConsP;
	my $tmpl = "";
	for(my $i = $hdata->{svpos0} - $extend_region; $i <= $hdata->{svpos1} + $extend_region; $i++){
		my $alnhit = 0;
		foreach my $qgenome (@{$QG}){
			if($haln->{$dbseqid}{$qgenome}{$i} && $haln->{$dbseqid}{$qgenome}{$i} == 1){
				$alnhit += 1;
			}
		}
		if($num_qg <= 4){
			if($num_qg == $alnhit){
				push(@ConsP, $i);
					$tmpl .= "$i\t$num_qg\t$alnhit\n";
			}
		}
		else{
			if( ($num_qg >= 10 && $num_qg - $alnhit <= 1) || $alnhit / $num_qg >= 0.7){
				push(@ConsP, $i);
				$tmpl .= "$i\t$num_qg\t$alnhit\n";
			}
		}
	}
	
	if(@ConsP){
		@ConsP = sort{$a <=> $b} @ConsP;
		my $prevcp = 0;
		foreach my $cp (@ConsP){
			if(! $prevcp){
				$prevcp = $cp;
			}
			else{
				if($cp - $prevcp >= $th_sep0){
					print " - user-specified svpos0 [$hdata->{svpos0}] => [$prevcp] (revised)\n";
					$hdata->{svpos0} = $prevcp;
					$revpos++;
					last;
				}
				else{
					$prevcp = $cp;
				}
			}
		}
		
		@ConsP = sort{$b <=> $a} @ConsP;
		$prevcp = 0;
		foreach my $cp (@ConsP){
			if(! $prevcp){
				$prevcp = $cp;
			}
			else{
				if($prevcp - $cp >= $th_sep0){
					print " - user-specified svpos1 [$hdata->{svpos1}] => [$prevcp] (revised)\n";
					$hdata->{svpos1} = $prevcp;
					$revpos++;
					last;
				}
				else{
					$prevcp = $cp;
				}
			}
		}
	}
#	open(my $fh, ">_tmp.$ex.tsv");
#	print $fh $tmpl;
#	close $fh;
	
	if($revpos > 0){
		last;
	}
	else{
		print " - try [$ex] | +/- [$extend_region] bp -> not changed\n";
	}
}

return $hdata;
}


#---------------------------------------------------------------------
sub Find_boundary{
my ($hdata, $dbseqid, $flspan, $nstep, $mode_str, $t) = @_;

my $dbgenome = $hdata->{dbgenome};
my $DS = $hdata->{DS};
my $QG = $hdata->{QG};
my $num_ds = @{$DS};
my $num_qg = @{$QG};
my $haln = $hdata->{aln};
my $hqpos = $hdata->{hqpos};

my ($err, $c3p0, $c3p1, $c5p0, $c5p1) = (0, 0, 0, 0, 0);

my $rl3 = "";
my $AoC3 = [];
for(my $i = $hdata->{svpos0} + $flspan; $i >= $hdata->{pos0}{$dbseqid} + $flspan; $i -= $nstep){
	my $p0 = $i - $flspan;
	my $p1 = $i;
	
	my @PV;
	my $num_match = 0;
	my $num_unique = 0;
	foreach my $qgenome (@{$QG}){
		if($haln->{$dbseqid}{$qgenome}{$p0} && $haln->{$dbseqid}{$qgenome}{$p0} == 1 && $haln->{$dbseqid}{$qgenome}{$p1} && $haln->{$dbseqid}{$qgenome}{$p1} == 1){
			$num_unique++;
		}
		
		my $alnhit = 0;
		for(my $j = $p0; $j <= $p1; $j++){
			if($haln->{$dbseqid}{$qgenome}{$j} && $haln->{$dbseqid}{$qgenome}{$j} == 1){
				$alnhit += 1;
			}
#				elsif($haln->{$dbseqid}{$qgenome}{$j} && $haln->{$dbseqid}{$qgenome}{$j} > 1){
#					$alnhit -= 1;
#				}
		}
		my $pcnt_aln = $alnhit / $flspan * 100;
		my $pcnt_str = sprintf("%.1f", $pcnt_aln);
		push(@PV, $pcnt_str);
		
		if($pcnt_aln >= $pcnt_th){
			$num_match++;
		}
	}
	if($num_unique == $num_qg && $num_match == $num_qg){
		my $avr_qpos1 = 0;
		my $num_define_qpos = 0;
		my @QP0;
		my @QP1;
		foreach my $qgenome (@{$QG}){
			if(defined $hqpos->{$dbseqid}{$qgenome}{$p1}){
				$avr_qpos1 += $hqpos->{$dbseqid}{$qgenome}{$p1};
				push(@QP0, $hqpos->{$dbseqid}{$qgenome}{$p0});
				push(@QP1, $hqpos->{$dbseqid}{$qgenome}{$p1});
				$num_define_qpos++;
			}
		}
		if($num_define_qpos == $num_qg){
			$avr_qpos1 = $avr_qpos1 / $num_qg;
			my @tmp;
			push(@tmp, $avr_qpos1);
			push(@tmp, $p0);
			push(@tmp, $p1);
			push(@tmp, \@QP0);
			push(@tmp, \@QP1);
			push(@{$AoC3}, \@tmp);
		}
	}
}
if(@{$AoC3}){
	@{$AoC3} = sort {$b->[0] <=> $a->[0]} @{$AoC3};
	$c3p0 = $AoC3->[0][1];
	$c3p1 = $AoC3->[0][2];
	print " [$mode_str] | 3'-flanking -> [$c3p0 - $c3p1] (>= $pcnt_th \% unique match in [$num_qg] genomes)\n";
	
	foreach my $A (@{$AoC3}){
		$rl3 .= "$A->[1]\t$A->[2]\n";
	}
}
else{
#	print "! failed to find conserved region (3'-flanking)\n";
	$err++;
}

my $rl5 = "";
my $AoC5 = [];
for(my $i = $hdata->{svpos1} - $flspan; $i <= $hdata->{pos1}{$dbseqid} - $flspan; $i += $nstep){
	my $p0 = $i;
	my $p1 = $i + $flspan;
	
	my @PV;
	my $num_match = 0;
	my $num_unique = 0;
	foreach my $qgenome (@{$QG}){
		if($haln->{$dbseqid}{$qgenome}{$p0} && $haln->{$dbseqid}{$qgenome}{$p0} == 1 && $haln->{$dbseqid}{$qgenome}{$p1} && $haln->{$dbseqid}{$qgenome}{$p1} == 1){
			$num_unique++;
		}
		
		my $alnhit = 0;
		for(my $j = $p0; $j <= $p1; $j++){
			if($haln->{$dbseqid}{$qgenome}{$j} && $haln->{$dbseqid}{$qgenome}{$j} == 1){
				$alnhit += 1;
			}
#				elsif($haln->{$dbseqid}{$qgenome}{$j} && $haln->{$dbseqid}{$qgenome}{$j} > 1){
#					$alnhit -= 1;
#				}
		}
		my $pcnt_aln = $alnhit / $flspan * 100;
		my $pcnt_str = sprintf("%.1f", $pcnt_aln);
		push(@PV, $pcnt_str);
		
		if($pcnt_aln >= $pcnt_th){
			$num_match++;
		}
	}
	if($num_unique == $num_qg && $num_match == $num_qg){
		my $avr_qpos0 = 0;
		my $num_define_qpos = 0;
		my @QP0;
		my @QP1;
		foreach my $qgenome (@{$QG}){
			if(defined $hqpos->{$dbseqid}{$qgenome}{$p1}){
				$avr_qpos0 += $hqpos->{$dbseqid}{$qgenome}{$p1};
				push(@QP0, $hqpos->{$dbseqid}{$qgenome}{$p0});
				push(@QP1, $hqpos->{$dbseqid}{$qgenome}{$p1});
				$num_define_qpos++;
			}
		}
		if($num_define_qpos == $num_qg){
			$avr_qpos0 = $avr_qpos0 / $num_qg;
			my @tmp;
			push(@tmp, $avr_qpos0);
			push(@tmp, $p0);
			push(@tmp, $p1);
			push(@tmp, \@QP0);
			push(@tmp, \@QP1);
			push(@{$AoC5}, \@tmp);
		}
	}
}
if(@{$AoC5}){
	@{$AoC5} = sort {$a->[0] <=> $b->[0]} @{$AoC5};
	$c5p0 = $AoC5->[0][1];
	$c5p1 = $AoC5->[0][2];
	print " [$mode_str] | 5'-flanking -> [$c5p0 - $c5p1] (>= $pcnt_th \% unique match in [$num_qg] genomes)\n";
	
	foreach my $A (@{$AoC5}){
		$rl5 .= "$A->[1]\t$A->[2]\n";
	}
}
else{
#	print "! failed to find conserved region (5'-flanking)\n";
	$err++;
}

my $ans = "$t\t$err\t$c3p0\t$c3p1\t$c5p0\t$c5p1";
my @ANS = split(/\t/, $ans);

my $rh = {};
$rh->{ANS} = \@ANS;
$rh->{rl3} = $rl3;
$rh->{rl5} = $rl5;

return $rh;
}


#---------------------------------------------------------------------
sub Sort_by_SVlength{
my $lines = shift;

my @L = split(/\n/, $lines);
my $AoA = [];
foreach my $line (@L){
	my @A = split(/\t/, $line);
	push(@{$AoA}, \@A);
}
@{$AoA} = sort {$b->[5] <=> $a->[5]} @{$AoA};

return $AoA;
}


#---------------------------------------------------------------------
sub Multialign_and_clip{
my ($bin_varcomb, $bin_clustalw, $tmpdir, $sv3pos, $sv5pos, $dbsvseq, $RSVL, $tagid, $th_intrasep, $th_clwbreak) = @_;

my $logf = "./".$tmpdir."/log_clustalw_".$tagid.".txt";
#if(-e $logf){
#	system("rm $logf");
#}

my $htmp = {};
my $fasta = ">REF\n".$dbsvseq."\n";
my $ialt = 1;
foreach my $E (@{$RSVL}){
	my $ID = "A".$ialt;
	$fasta .= ">".$ID."\n".$E->[3]."\n";
	$htmp->{$ID} = $E;
	$ialt++;
}

my $bf = "./".$tmpdir."/clsw_".$tagid.".fasta";
if($fasta){
	open(my $rfh, ">", $bf);
	print $rfh $fasta;
	close $rfh;
}

my $aln = "./".$tmpdir."/clsw_".$tagid.".aln";
my $cmd = "$bin_clustalw -INFILE=$bf -OUTFILE=$aln -STATS=$logf > /dev/null 2>&1";
if(system("$cmd") != 0){
	print "! failed. | cmd=[$cmd]\n";
	die;
}

my $judge_rev = "false";
if(-e $aln){
	open(my $fh, "<", $aln) or die;
	my $rl = "";
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			$rl .= "\n";
		}
		else{
			$rl .= $line."\n";
		}
	}
	close $fh;
	
	$rl =~ s/CLUSTAL 2.1 multiple sequence alignment\n\n\n//;
	my @ALN = split(/\n\n/, $rl);
	my $is;
	my $refseq;
	my $cns;
	my $haseq = {};
	foreach my $elem (@ALN){
		my @subL = split(/\n/, $elem);
		if(! defined $is){
			foreach my $line (@subL){
				my $str0 = substr($line, 0, 3);
				if($str0 eq 'REF'){
					my @Char = split(//, $line);
					my $nC = @Char;
					for(my $i = 3; $i < $nC; $i++){
						if($Char[$i] && ($Char[$i] =~ /-/ || $Char[$i] =~ /[a-z]/i) ){
							$is = $i;
							last;
						}
					}
				}
			}
			if(! defined $is){
				print "! error : unable to find pos0 of alignment...\n";
				die;
			}
		}
		
		foreach my $line (@subL){
			my $str0 = substr($line, 0, 3);
			if($str0 =~ /A\d{1,2}/){
				$str0 =~ s/\s//g;
				$haseq->{$str0} .= substr($line, $is);
			}
			elsif($str0 eq 'REF'){
				$refseq .= substr($line, $is);
			}
			else{
				$cns .= substr($line, $is);
			}
		}
	}
	
	my $cnslen = length($cns);
	my $cnstmp = $cns;
	$cnstmp =~ s/\*//g;
	my $nmatch = $cnslen - length($cnstmp);
	
	my $rlen = length($refseq);
	if($rlen != $cnslen){
		print "! error : unmatched consensus alignment seq=[$rlen] but *=[$cnslen]...\n";
		die;
	}
	
	print " - [$rlen] alignment bp\n";
	my @Rseq = split(//, $refseq);
	my @CNS = split(//, $cns);
	my @HP;
	for(my $i = 0; $i < $rlen; $i++){
		if($Rseq[$i] && $Rseq[$i] ne '-' && $CNS[$i] && $CNS[$i] eq '*'){
			push(@HP, $i);
		}
	}
	
	my $nHP = @HP;
	my $AoH = [];
	my $prev;
	for(my $i = 0; $i < $nHP; $i++){
		if(! defined $HP[$i]){
			next;
		}
		
		if(! defined $prev){
			$prev = $HP[$i];
		}
		else{
			if($HP[$i] - $HP[$i - 1] > $th_clwbreak){
				my $sublen = abs($prev - $HP[$i - 1]);
#				print " conserved = [$prev - $HP[$i - 1] ($sublen)]\n";
				my @tmp;
				push(@tmp, $prev);
				push(@tmp, $HP[$i - 1]);
				push(@{$AoH}, \@tmp);
				$prev = $HP[$i];
			}
		}
	}
	if(defined $prev){
		my $sublen = abs($prev - $HP[$nHP - 1]);
#		print " conserved = [$prev - $HP[$nHP - 1] ($sublen)]\n";
		my @tmp;
		push(@tmp, $prev);
		push(@tmp, $HP[$nHP - 1]);
		push(@{$AoH}, \@tmp);
	}
	
	my $revp0 = 0;
	my $revp1 = $rlen - 1;
	my $num_AoH = @{$AoH};
	my $A0 = $AoH->[0];
	my $A1 = $AoH->[$num_AoH - 1];
	if($A0->[1] < $th_intrasep){
		my $sublen = abs($A0->[0] - $A0->[1]);
		print " - clip 3'-conserved = [$A0->[0] - $A0->[1] ($sublen)]\n";
		$revp0 = $A0->[1];
		$judge_rev = "true";
	}
	if($rlen - $A1->[0] < $th_intrasep){
		my $sublen = abs($A1->[0] - $A1->[1]);
		print " - clip 5'-conserved = [$A1->[0] - $A1->[1] ($sublen)]\n";
		$revp1 = $A1->[0];
		$judge_rev = "true";
	}
	
	if($judge_rev eq 'true'){
#			my @tmp;
#			push(@tmp, $hsubvars->{$ori_seqALT}{n});
#			push(@tmp, $hsubvars->{$ori_seqALT}{cnt});
#			push(@tmp, sprintf("%.1f", $hsubvars->{$ori_seqALT}{cnt} / $num_allalt) );
#			push(@tmp, $longest_mergedseq);
#			push(@tmp, $msublenA);
#			push(@tmp, $mlendfabs);
#			push(@tmp, $merged_samples_str);
#			push(@{$mAoALTs}, \@tmp);
		
		my $clipped3 = substr($refseq, 0, $revp0 + 1);
		$clipped3 =~ s/A//gi;
		$clipped3 =~ s/C//gi;
		$clipped3 =~ s/G//gi;
		$clipped3 =~ s/T//gi;
		$clipped3 =~ s/N//gi;
		my $len_clip3 = 0;
		if($clipped3){
			$len_clip3 = length($clipped3);
		}
		
		my $lendbseq_ori = length($dbsvseq);
		$dbsvseq = substr($refseq, $revp0 + 1, $revp1 - $revp0 + 1);
		$dbsvseq =~ s/-//g;
		my $lendbseq = length($dbsvseq);
		
		my $sv3pos_ori = $sv3pos;
		my $sv5pos_ori = $sv5pos;
		$sv3pos += $revp0 + 1 - $len_clip3;
		$sv5pos = $sv3pos + $lendbseq - 1;
		print " - svpos [$sv3pos_ori - $sv5pos_ori] revised to [$sv3pos - $sv5pos]\n";
		print " - length of [REF] [$lendbseq_ori] revised to [$lendbseq]\n";
		
		my $RSVL2 = [];
		my @AID = keys(%{$htmp});
		@AID = sort {$a cmp $b} @AID;
		foreach my $aid (@AID){
			if($haseq->{$aid}){
				my $E = $htmp->{$aid};
				my $orialen = length($E->[3]);
				$E->[3] = substr($haseq->{$aid}, $revp0, $revp1 - $revp0 + 1);
				$E->[3] =~ s/-//g;
				$E->[4] = length($E->[3]);
				$E->[5] = abs($E->[4] - $lendbseq);
				push(@{$RSVL2}, $E);
				print " - length of [$aid] [$orialen] revised to [$E->[4]]\n";
			}
			else{
				print " - missing info for [$aid] ... (skip)\n";
			}
		}
		$RSVL = $RSVL2;
	}
	else{
		print " - no change made\n";
	}
	system("rm $bf");
#	system("rm $aln");
}

return($judge_rev, $sv3pos, $sv5pos, $dbsvseq, $RSVL);
}


#---------------------------------------------------------------------
sub MergeSVdups{
my ($bin_varcomb, $bin_matcher, $tmpdir, $data, $hsubvars, $num_allalt, $lenR, $ng, $tagid, $prefix) = @_;

my $logf = "./".$tmpdir."/log_".$ng."_".$tagid.".txt";
#if(-e $logf){
#	system("rm $logf");
#}

my @L = split(/\n/, $data);
my $AoV = [];
foreach my $line (@L){
	my @A = split(/\t/, $line);
	push(@{$AoV}, \@A);
}

my $num_ALTs = @{$AoV};
my $mAoALTs = [];
#if($num_ALTs == 1){
#	print " - [$ng] [u] | not merged with any\n";
#	my $ori_seqALT = $AoV->[0][8];
#	my $msublenA = length($ori_seqALT);
#	my $mlendfabs = abs($lenR - $msublenA);
#	
#	my @tmp;
#	push(@tmp, $hsubvars->{$ori_seqALT}{n});
#	push(@tmp, $hsubvars->{$ori_seqALT}{cnt});
#	push(@tmp, sprintf("%.1f", $hsubvars->{$ori_seqALT}{cnt} / $num_allalt) );
#	push(@tmp, $ori_seqALT);
#	push(@tmp, $msublenA);
#	push(@tmp, $mlendfabs);
#	push(@tmp, $AoV->[0][0]);
#	push(@{$mAoALTs}, \@tmp);
#}
#else{
if($num_ALTs >= 1){
	@{$AoV} = sort {$b->[9] <=> $a->[9]} @{$AoV};		# sort by length
	
	my $hoverlapskip = {};
	for(my $i = 0; $i < $num_ALTs; $i++){
		if($hoverlapskip->{$i}){
			next;
		}
		my $ori_seqALT = $AoV->[$i][8];
		
		my $aseq = "./".$tmpdir."/SV_".$prefix."_".$ng."_aseq.fasta";
		my $bseq = "./".$tmpdir."/SV_".$prefix."_".$ng."_bseq.fasta";
		
		open(my $afh, ">", $aseq) or die;
		print $afh ">aseq\n$AoV->[$i][8]";
		close $afh;
		
		my $nrmerged = {};
		my $hmergedseq = {};
		my $heachskip = {};
		my $num_mergedseq = 0;
		for(my $j = $i + 1; $j < $num_ALTs; $j++){
			open(my $bfh, ">", $bseq) or die;
			print $bfh ">bseq\n$AoV->[$j][8]";
			close $bfh;
			
			my $tmp_alnfile = "./".$tmpdir."/SV_".$prefix."_".$ng."_".$i."_".$j.".txt";
			my $tmp_ansfile = "./".$tmpdir."/SV_".$prefix."_".$ng."_".$i."_".$j.".ans";
			my $cmd_matcher = "$bin_varcomb $bin_matcher $aseq $bseq $tmp_alnfile $tmp_ansfile >> $logf 2>&1";
			
			if(system($cmd_matcher) != 0){
				print "! [$ng] : [$cmd_matcher] failed.\n";
				die;
				
				if(-e $tmp_alnfile){
					system("rm $tmp_alnfile");
				}
				if(-e $bseq){
					system("rm $bseq");
				}
				next;
			}
			if(-e $tmp_ansfile){
				open(my $afh, "<", $tmp_ansfile);
				my $tmp_mergedseq;
				while(my $line = <$afh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					if($line && $line ne 'null'){
						$tmp_mergedseq .= $line;
						$hoverlapskip->{$j} = 1;
						$heachskip->{$j} = 1;
	#					$hsubvars->{$ori_seqALT}{n} += $hsubvars->{$AoV->[$j][8]}{n};
						$hsubvars->{$ori_seqALT}{cnt} += $hsubvars->{$AoV->[$j][8]}{cnt};
					}
				}
				close $afh;
				
				if(defined $tmp_mergedseq){
					$hmergedseq->{$tmp_mergedseq} = 1;
					$num_mergedseq++;
					$nrmerged->{$AoV->[$j][0]} = 1;
				}
				system("rm $tmp_ansfile");
			}
			if(-e $tmp_alnfile){
				system("rm $tmp_alnfile");
			}
			if(-e $bseq){
				system("rm $bseq");
			}
		}
		if(-e $aseq){
			system("rm $aseq");
		}
		if($num_mergedseq > 0){
			$nrmerged->{$AoV->[$i][0]} = 1;
			my @tmpMerged = keys(%{$hmergedseq});
			my $tmp_overlapseq = 0;
			my $tmpAoA = [];
			foreach my $tmpseq (@tmpMerged){
				my $tmplen = length($tmpseq);
				my @mtmp;
				push(@mtmp, $tmpseq);
				push(@mtmp, $tmplen);
				push(@{$tmpAoA}, \@mtmp);
				$tmp_overlapseq++;
			}
			@{$tmpAoA} = sort {$b->[1] <=> $a->[1]} @{$tmpAoA};
			
			my $longest_mergedseq = $tmpAoA->[0][0];
			my $num_update = 0;
			open(my $afh, ">", $aseq);
			print $afh ">aseq\n$tmpAoA->[0][0]";
			close $afh;
			
			foreach my $mtmp (@{$tmpAoA}){
				open(my $bfh, ">", $bseq);
				print $bfh ">bseq\n$mtmp->[0]";
				close $bfh;
				
				my $tmp_alnfile = "./".$tmpdir."/SV_".$prefix."_".$ng."_".$i."_x.txt";
				my $tmp_ansfile = "./".$tmpdir."/SV_".$prefix."_".$ng."_".$i."_x.ans";
				my $cmd_matcher = "$bin_varcomb $bin_matcher $aseq $bseq $tmp_alnfile $tmp_ansfile >> $logf 2>&1";
				
				if(system($cmd_matcher) != 0){
					if(-e $tmp_alnfile){
						system("rm $tmp_alnfile");
					}
					if(-e $bseq){
						system("rm $bseq");
					}
					next;
				}
				if(-e $tmp_ansfile){
					open(my $afh, "<", $tmp_ansfile);
					my $tmp_mergedseq;
					while(my $line = <$afh>){
						$line =~ s/\n//;
						$line =~ s/\r//;
						if($line && $line ne 'null'){
							$tmp_mergedseq .= $line;
						}
					}
					close $afh;
					
					if(defined $tmp_mergedseq){
						$longest_mergedseq = $tmp_mergedseq;
						open(my $afh, ">", $aseq);
						print $afh ">aseq\n$tmp_mergedseq";
						close $afh;
						$num_update++;
					}
					system("rm $tmp_ansfile");
				}
				if(-e $tmp_alnfile){
					system("rm $tmp_alnfile");
				}
				if(-e $bseq){
					system("rm $bseq");
				}
			}
			if(-e $aseq){
				system("rm $aseq");
			}
			
			$longest_mergedseq =~ s/N//gi;			# best
	#		$longest_mergedseq =~ s/NNNN/ACGT/gi;
	#		$longest_mergedseq =~ s/NNN/ACG/gi;
	#		$longest_mergedseq =~ s/NN/AC/gi;
	#		$longest_mergedseq =~ s/N/A/gi;
			
			my $msublenA = length($longest_mergedseq);
			my $mlendfabs = abs($lenR - $msublenA);
			my @NRMGS = keys(%{$nrmerged});
			@NRMGS = sort {$a cmp $b} @NRMGS;
			my $merged_samples_str = join(",", @NRMGS);
			
			my @tmp;
			push(@tmp, $hsubvars->{$ori_seqALT}{n});
			push(@tmp, $hsubvars->{$ori_seqALT}{cnt});
			push(@tmp, sprintf("%.1f", $hsubvars->{$ori_seqALT}{cnt} / $num_allalt) );
			push(@tmp, $longest_mergedseq);
			push(@tmp, $msublenA);
			push(@tmp, $mlendfabs);
			push(@tmp, $merged_samples_str);
			push(@{$mAoALTs}, \@tmp);
			
			print " - [$ng] [$i] | $num_mergedseq merged to $tmp_overlapseq | $num_update times updated -> longest = [$msublenA] bp\n";
			
			my @SkipJ = keys(%{$heachskip});
			@SkipJ = sort {$a <=> $b} @SkipJ;
			foreach my $j (@SkipJ){
#				my $gtnum = $AoALTs->[$j][0];
#				$hconvert4skip->{$gtnum} = $hsubvars->{$ori_seqALT}{n};
	#			print " -- merged_GT [$gtnum] -> [$hsubvars->{$ori_seqALT}{n}]\n";
			}
		}
		else{
			print " - [$ng] [$i] | not merged with any\n";
			my $msublenA = length($ori_seqALT);
			my $mlendfabs = abs($lenR - $msublenA);
			
			my @tmp;
			push(@tmp, $hsubvars->{$ori_seqALT}{n});
			push(@tmp, $hsubvars->{$ori_seqALT}{cnt});
			push(@tmp, sprintf("%.1f", $hsubvars->{$ori_seqALT}{cnt} / $num_allalt) );
			push(@tmp, $ori_seqALT);
			push(@tmp, $msublenA);
			push(@tmp, $mlendfabs);
			push(@tmp, $AoV->[$i][0]);
			push(@{$mAoALTs}, \@tmp);
		}
	}
}

my $rl = "";
if(@{$mAoALTs}){
	foreach my $tmp (@{$mAoALTs}){
		$rl .= join("\t", @{$tmp})."\t".$ng."\n";
	}
}

return $rl;
}


#---------------------------------------------------------------------
sub Sort_classify_SV{
my ($hgrp, $AoA, $th_ratiosv, $th_subsepr) = @_;

@{$AoA} = sort {$a->[9] <=> $b->[9]} @{$AoA};		# sort by length

my $numvar = 1;
my $i = 1;
foreach my $A (@{$AoA}){
	if(! defined $hgrp->{$i}{svlen}){
		$hgrp->{$i}{svlen} = $A->[9];
		$hgrp->{$i}{data} .= join("\t", @{$A})."\n";
	}
	else{
		if($hgrp->{$i}{svlen} / $A->[9] >= $th_ratiosv || $A->[9] / $hgrp->{$i}{svlen} >= $th_ratiosv || (abs($hgrp->{$i}{svlen} - $A->[9]) / $hgrp->{$i}{svlen} >= $th_subsepr || abs($hgrp->{$i}{svlen} - $A->[9]) / $A->[9] >= $th_subsepr) ){
			$i++;
			$hgrp->{$i}{svlen} = $A->[9];
			$hgrp->{$i}{data} .= join("\t", @{$A})."\n";
		}
		else{
			$hgrp->{$i}{data} .= join("\t", @{$A})."\n";
		}
	}
	print " [$i] [$hgrp->{$i}{svlen}] | [$A->[9]]\n";
}

return $hgrp;
}


#---------------------------------------------------------------------
sub Find_qpos{
my ($file, $qgenome, $dbseqid, $pos0, $pos1, $halnq, $th_ratiosv, $th_intrasep, $svlen0, $pcnt_aln, $pcnt_str, $policy_findqpos) = @_;

my $r = "";
my $verbose = "";
my $hitpos_info = "";
if($file && -e $file){
#	print "! reading [$file]...\n";
	open(my $fh, "<", $file) or die;
	my @Hpos0;
	my @Hpos1;
	my $prev_qpos1;
	my $prev_dbpos1;
	my $hindel = {};
	my $qseqid = "";
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		
		# Enrei400T2T_chr18:1669749-1701771	1569749	1801771	modFukuyutaka400_reference	chr18	Fukuyutaka400_chr18	1557903	1558301	modEnrei400T2T_reference	chr18	Enrei400T2T_chr18	1585547	1585945	398
		my @A = split(/\t/, $line);
		my $nA = @A;
		if($nA < 14 || $A[10] ne $dbseqid || $A[3] ne $qgenome){
			next;
		}
		
		my $qgenome = $A[3];
		if(! $qseqid){
			$qseqid = $A[5];
		}
		my $qpos0 = $A[6];
		my $qpos1 = $A[7];
		my $dbpos0 = $A[11];
		my $dbpos1 = $A[12];
		my $bpaln = $A[13];
		
		if(! $prev_qpos1){
			$prev_qpos1 = $A[7];
			$prev_dbpos1 = $A[$nA - 2];
		}
		else{
			if($dbpos0 - $prev_dbpos1 > 1){			# deletion in qgenome vs base
				my $diff = $dbpos0 - $prev_dbpos1;
				$hindel->{$dbpos0} = - $diff;
			}
			elsif($qpos0 - $prev_qpos1 > 1){		# insertion in qgenome vs base
				my $diff = $qpos0 - $prev_qpos1;
				$hindel->{$dbpos0} = $diff;
			}
			$prev_qpos1 = $A[7];
			$prev_dbpos1 = $A[$nA - 2];
		}
		
		my $coef = 0;
		my $intc = 0;
		if($policy_findqpos eq 'homologous_block'){
			if($A[$nA - 1] && $A[$nA - 1] eq 'Fw'){
				$coef = ($qpos1 - $qpos0) / ($dbpos1 - $dbpos0);
				$intc = $qpos0 - $coef * $dbpos0;
			}
			elsif($A[$nA - 1] && $A[$nA - 1] eq 'Rv'){
				$intc = $qpos1;
			}
		}
		elsif($policy_findqpos eq 'distinguish_direction'){
			if($A[$nA - 1] && $A[$nA - 1] eq 'Fw'){
				$coef = ($qpos1 - $qpos0) / ($dbpos1 - $dbpos0);
				$intc = $qpos0 - $coef * $dbpos0;
			}
			elsif($A[$nA - 1] && $A[$nA - 1] eq 'Rv'){
				$coef = - ($qpos1 - $qpos0) / ($dbpos1 - $dbpos0);
				$intc = $qpos1 - $coef * $dbpos0;
			}
		}
		
		if($dbpos0 <= $pos0 && $pos0 <= $dbpos1){
			my $hitpos0 = $coef * $pos0 + $intc;
			push(@Hpos0, $hitpos0);
			$hitpos_info .= "$qgenome\t$dbseqid\t$qpos0 - $qpos1 / $dbpos0 - $dbpos1\t$A[$nA - 1]\tstart\t$pos0\t$hitpos0\n";
		}
		if($dbpos0 <= $pos1 && $pos1 <= $dbpos1){
			my $hitpos1 = $coef * $pos1 + $intc;
			push(@Hpos1, $hitpos1);
			$hitpos_info .= "$qgenome\t$dbseqid\t$qpos0 - $qpos1 / $dbpos0 - $dbpos1\t$A[$nA - 1]\tend\t$pos1\t$hitpos1\n";
		}
	}
	close $fh;
	
	if(@Hpos0 && @Hpos1 && $pcnt_aln){
		@Hpos0 = sort {$a <=> $b} @Hpos0;
		@Hpos1 = sort {$b <=> $a} @Hpos1;
		my $hitpos0 = $Hpos0[0];
		my $hitpos1 = $Hpos1[0];
		
		my @DEL;
		my @INS;
		for(my $i = $hitpos0; $i <= $hitpos1; $i++){
			if($hindel->{$i}){
				if($hindel->{$i} < 0){
					push(@DEL, abs($hindel->{$i}));
				}
				elsif($hindel->{$i} > 0){
					push(@INS, abs($hindel->{$i}));
				}
			}
		}
		my $largest_del = 0;
		if(@DEL){
			@DEL = sort {$b <=> $a} @DEL;
			$largest_del = $DEL[0];
		}
		my $largest_ins = 0;
		if(@INS){
			@INS = sort {$b <=> $a} @INS;
			$largest_ins = $INS[0];
		}
		
		$hitpos0 += 1;
		$hitpos1 -= 1;
		my $svlen = $hitpos1 - $hitpos0 + 1;
		my $judge_svsep = "REF";
#		if(100 / $pcnt_aln >= $th_ratiosv || $svlen / $svlen0 >= $th_ratiosv || $svlen0 / $svlen >= $th_ratiosv || abs($svlen - $svlen0) >= $th_intrasep){
#			$judge_svsep = "SV";
#		}
		if(100 / $pcnt_aln >= $th_ratiosv){
			$judge_svsep = "SV1";
		}
		elsif($svlen / $svlen0 >= $th_ratiosv){
			$judge_svsep = "SV2";
		}
		elsif($svlen0 / $svlen >= $th_ratiosv){
			$judge_svsep = "SV3";
		}
		elsif(abs($svlen - $svlen0) >= $th_intrasep){
			$judge_svsep = "SV4";
		}
		
		$verbose = " [$hitpos0]~(target $svlen bp)~[$hitpos1] | [$qgenome] | \%unique_match=[$pcnt_str] | judge=[$judge_svsep]\n";
		$r = "$qgenome\t$qseqid\t$hitpos0\t$hitpos1\t$largest_del\t$largest_ins\t$judge_svsep";
	}
}

return ($r, $verbose, $hitpos_info);
}


#---------------------------------------------------------------------
sub Read_data{
my $file = shift;
my $use_rvaln = shift;
my $policy_findqpos = shift;

my $hash = {};
my $dbgenome = "";
if($file && -e $file){
#	print "! reading [$file]...\n";
	open(my $fh, "<", $file) or die;
	my $haln = {};
	my $hqpos = {};
	my $nhit = {};
	my $nrpos = {};
	my $nrqg = {};
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		
		# Enrei400T2T_chr18:1669749-1701771	1569749	1801771	modFukuyutaka400_reference	chr18	Fukuyutaka400_chr18	1557903	1558301	modEnrei400T2T_reference	chr18	Enrei400T2T_chr18	1585547	1585945	398
		my @A = split(/\t/, $line);
		my $nA = @A;
		if($nA < 15){
			next;
		}
		if($use_rvaln eq 'false' && $A[$nA - 1] && $A[$nA - 1] eq 'Rv'){
			next;
		}
		
		if(! $hash->{targetsv}){
			$hash->{targetsv} = $A[0];
			my @B = split(/\:/, $A[0]);
			my @P;
			if($B[1] =~ /-/){
				@P = split(/-/, $B[1]);
			}
			if($B[1] =~ /\.\./){
				@P = split(/\.\./, $B[1]);
			}
			if($P[0] && $P[1] && $P[0] =~ /\d/ && $P[0] !~ /\D/ && $P[1] =~ /\d/ && $P[1] !~ /\D/ && $P[0] < $P[1]){
				$hash->{svpos0} = $P[0];
				$hash->{svpos1} = $P[1];
			}
		}
		
		my $tpos0 = $A[1];
		my $tpos1 = $A[2];
		my $qgenome = $A[3];
		my $qseqid = $A[5];
		my $qpos0 = $A[6];
		my $qpos1 = $A[7];
		if(! $dbgenome){
			$dbgenome = $A[8];
		}
		my $dbseqid = $A[10];
		my $dbpos0 = $A[11];
		my $dbpos1 = $A[12];
		my $bpaln = $A[13];
		my $dr = $A[14];
		
		my $coef = 0;
		my $intc = 0;
		if($policy_findqpos eq 'homologous_block'){
			if($A[$nA - 1] && $A[$nA - 1] eq 'Fw'){
				$coef = ($qpos1 - $qpos0) / ($dbpos1 - $dbpos0);
				$intc = $qpos0 - $coef * $dbpos0;
			}
			elsif($A[$nA - 1] && $A[$nA - 1] eq 'Rv'){
				$intc = $qpos1;
			}
		}
		elsif($policy_findqpos eq 'distinguish_direction'){
			if($A[$nA - 1] && $A[$nA - 1] eq 'Fw'){
				$coef = ($qpos1 - $qpos0) / ($dbpos1 - $dbpos0);
				$intc = $qpos0 - $coef * $dbpos0;
			}
			elsif($A[$nA - 1] && $A[$nA - 1] eq 'Rv'){
				$coef = - ($qpos1 - $qpos0) / ($dbpos1 - $dbpos0);
				$intc = $qpos1 - $coef * $dbpos0;
			}
		}
		
		for(my $i = $dbpos0; $i <= $dbpos1; $i++){
			if($tpos0 <= $i && $i <= $tpos1){
				$haln->{$dbseqid}{$qgenome}{$i} += 1;
				$nhit->{$dbseqid} += 1;
				$nrqg->{$qgenome}{$qseqid} = 1;
				$nrpos->{$dbseqid}{$i} = 1;
				$hqpos->{$dbseqid}{$qgenome}{$i} = $coef * $i + $intc;
			}
		}
	}
	close $fh;
	
	my @NRDS = keys(%{$haln});
	@NRDS = sort {$a cmp $b} @NRDS;
	$hash->{aln} = $haln;
	$hash->{hqpos} = $hqpos;
	$hash->{DS} = \@NRDS;
	$hash->{dbgenome} = $dbgenome;
	
	my @NRQG = keys(%{$nrqg});
	@NRQG = sort {$a cmp $b} @NRQG;
	$hash->{nrqg} = $nrqg;
	$hash->{QG} = \@NRQG;
	my $num_qg = @NRQG;
	
	foreach my $dbseqid (@NRDS){
		my $htmp = $nrpos->{$dbseqid};
		my @P = keys(%{$htmp});
		@P = sort {$a <=> $b} @P;
		my $nP = @P;
		my $pos0 = $P[0];
		my $pos1 = $P[$nP - 1];
		$hash->{pos0}{$dbseqid} = $pos0;
		$hash->{pos1}{$dbseqid} = $pos1;
		my $avr_nhit = sprintf("%.2f", $nhit->{$dbseqid} / ($pos1 - $pos0) / $num_qg);
		$hash->{avr_nhit}{$dbseqid} = $avr_nhit;
	}
}

return $hash;
}


#-------------------------------------------------------------------------------
sub Read_datalist_rev{
my $file = shift;

print "! reading data list [$file]...\n";
open(my $fh, "<", $file);
my $rh = {};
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
				if($A[$i] && $A[$i] =~ /\//){
					my @D = split(/\//, $A[$i]);
					$A[$i] = pop(@D);
				}
				
				if($H[$i] eq 'qpsl' || $H[$i] eq 'qgff' || $H[$i] eq 'chralias' || $H[$i] eq 'prev_result' || $H[$i] eq 'dbgff' || $H[$i] eq 'genelist'){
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
				
				print " [$cnt] : db=[$hash->{dbfasta}] q=[$hash->{qfasta}] <OK>\n";
				$rh->{$qpref} = $hash->{qfasta};
				push(@{$AoA}, $hash);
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
#	print "! dbfasta and dbgff are unique : [$NRF[0]] [$NRG[0]] <OK>\n";
	$unique_reffasta = $NRF[0];
	$unique_refgff = $NRG[0];
}
elsif($err == 0){
#	print "\n! error : duplicated dbfasta and/or dbgff entries...\n";
#	print "  - [$num_NRF] dbfasta : @NRF\n";
#	print "  - [$num_NRG] dbgff : @NRG\n";
	$err = 1;
}
#if($err == 0){
#	print "! total [$cnt] samples\n";
#}

return ($AoA, $rh, $err);
}


#---------------------------------------------------------------------
sub Read_fasta_as_hash{
my $file = shift;

#print "! reading [$file] as hash ...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
my $cnt = 0;
my $ID;
my $seq;
my $total_len = 0;
my @SID;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	my @A = split(/\t/, $line);
	if($line =~ /\>/){
		unless($cnt == 0){
			if($hash->{$ID}){
				#print "! duplicated seq ID : [$ID]\n";
			}
			
			my $len = length($seq);
			$hash->{$ID}{seq} = $seq;
			$hash->{$ID}{len} = $len;
			$total_len += $len;
			push(@SID, $ID);
		}
		
		$ID = $line;
		$ID =~ s/\>//;
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		$seq = "";
		$cnt++;
	}
	else{
		if($line){
			$seq .= $line;
		}
	}
}
close $fh;

if($seq){
	if($hash->{$ID}){
		#print "! duplicated seq ID : [$ID]\n";
	}
	
	my $len = length($seq);
	$hash->{$ID}{seq} = $seq;
	$hash->{$ID}{len} = $len;
	$total_len += $len;
	push(@SID, $ID);
}

my $numID = @SID;

#print "! total [$numID] sequence ID, total [$total_len] bp\n";

return $hash;
}



