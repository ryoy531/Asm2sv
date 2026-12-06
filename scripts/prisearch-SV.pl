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
$version .= "prisearch-SV.pl version 1.00\n";
$version .= "last update: [2026\/10\/17]\n";
$version .= "copyright: ryoichi yano\n";

#print $version;

#-------------------------------------------------------------------------------

#---------------------------------------------------------//
my $help_command =<<"EOS";
Basic usage: 
  /path/to/prisearch-SV.pl -d [reference fasta] -l [primary list of target SV] -q [query fasta] -a [psl] -c [chralias] -s [flanking span range] -t [CPU thread]

--db or -d            : reference sequence (fasta, required)
--list or -l          : primary list of target SV to be analyzed (text, required)
--query or -q         : query fasta (fasta, required)
--alignpsl or -a      : LAST alignment (psl, required)
--chralias or -c      : chromosome ID alias info (tsv, required)
--span or -s          : length of flanking region to be assessed (sliding window)
--range or -r         : range of flanking region search
--use_rvaln or -u     : use Rv alignment as conserved microsynteny region
--thread or -t        : CPU thread number (default 8)
--help or -h          : display usage
EOS

#---------------------------------------------------------//
my $script_path = $FindBin::Bin;
my $wpath = getcwd();
#my $HOME = File::HomeDir->my_home;

#---------------------------------------------------------//
#gettin parameters from command line
my $dir;
my $dbfasta;
my $svlist;
my $qfasta;
my $qpsl;
my $chrinfo;
my $cpu;
my $flspan;
my $flsrange;		# search range
my $th_match;
my $use_rvaln;
my $redo_examine;
my $help;
my $test;

GetOptions('--db=s' => \$dbfasta, '--list=s' => \$svlist, '--query=s' => \$qfasta, '--alignpsl=s' => \$qpsl, '--chralias=s' => \$chrinfo, '--thread=i' => \$cpu, '--span=i' => \$flspan, '--range=i' => \$flsrange, '--use_rvaln' => \$use_rvaln, '--help' => \$help);

my $status = "OK";
if(! $dbfasta || ! -e $dbfasta){
	print "! missing db fasta\n";
	$status = "missing";
}
if(! $svlist || ! -e $svlist){
	print "! missing target gene ID list\n";
	$status = "missing";
}
if(! $qfasta){
	print "! missing query fasta\n";
	$status = "missing";
}
elsif(! -e $qfasta){
	print "! missing query fasta [$qfasta]\n";
	$status = "missing";
}
if(! $qpsl || ! -e $qpsl){
	print "! missing last alignment psl file\n";
	$status = "missing";
}
if(! $flspan || $flspan =~ /\D/){
	print "! missing --span\n";
	$status = "missing";
}
if(! $flsrange || $flsrange =~ /\D/){
	print "! missing --range\n";
	$status = "missing";
}
if(! $chrinfo || ! -e $chrinfo){
	print "! missing chr ID alias info\n";
	$status = "missing";
}
if($status eq 'missing' || defined $help){
	print "\n$help_command";
	goto END;
}

if(! $th_match || $th_match =~ /\D/ || $th_match !~ /\d/){
	$th_match = 2000;
}
unless($cpu){
	$cpu = 8;
}
elsif($cpu =~ /\D/){
	$cpu = 8;
}
elsif($cpu > 128){
	$cpu = 128;
}
unless($test){
	$test = 0;
}
my $cpu_blast = $cpu;

my $dbprefix = Personal_settings::Prefix($dbfasta);
my $qprefix = Personal_settings::Prefix($qfasta);
my $lsvprefix = Personal_settings::Prefix($svlist);

if(! defined $dir){
	$dir = "_".$dbprefix."_".$qprefix."_".$lsvprefix;
}

my $log = "\n";
$log .= "! reference fasta     : [$dbfasta]\n";
$log .= "! target gene list    : [$svlist]\n";
$log .= "! chr alias info      : [$chrinfo]\n";
$log .= "! query fasta         : [$qfasta]\n";
$log .= "! query alignment psl : [$qpsl]\n";
$log .= "! psl match threshold : [$th_match] bp\n";
#$log .= "! output dir          : [$dir]\n";
$log .= "! search for conserved flanking seq region of [$flspan] bp between range of [$flsrange] bp\n";
if($use_rvaln){
	$log .= "! use reverse aln     : [true]\n";
}

print $log,"\n";

#---------------------------------------------------------------//
#unless(-e $dir){
#	system("mkdir $dir");
#}
#chdir $dir;

#$dbfasta = Personal_settings::LnFile($dbfasta);
#$svlist = Personal_settings::LnFile($svlist);
#$qfasta = Personal_settings::LnFile($qfasta);
#$qpsl = Personal_settings::LnFile($qpsl);
#$chrinfo = Personal_settings::LnFile($chrinfo);

if(-e $svlist && -e $qpsl){
	my $hseqinfo = {};
	if($chrinfo && $chrinfo ne 'null' && -e $chrinfo){
		$hseqinfo = Personal_asm2sv::Read_seqinfo($chrinfo);
	}
	my $hdbseq = Personal_settings::Read_fasta_as_hash($dbfasta);
	my $AoSV = Personal_asm2sv::Read_userSVlist($svlist, $hseqinfo, $hdbseq, $dbprefix, $flsrange);
	my $numq = @{$AoSV};
	
	print "\n! searching for alignment position...\n";
	my $d = int($numq / $cpu) + 1;
	if($numq % $cpu == 0){
		$d = int($numq / $cpu);
	}
	for(my $i = 0; $i < $d; $i++){
		my $p0 = $i * $cpu;
		my $p1 = ($i + 1) * $cpu;
		
		my $thrs = [];
		for(my $j = $p0; $j < $p1; $j++){
			if($AoSV->[$j]){
				my $presearch = Read_prev($AoSV->[$j][5], $qprefix);
				if($presearch eq 'false'){
					my $thr = threads->new(\&Find_flanking_hitaln, $qpsl, $qfasta, $qprefix, $dbprefix, $dbfasta, $chrinfo, $AoSV->[$j], $flspan, $flsrange, $th_match, $use_rvaln, $j);
					push(@{$thrs}, $thr);
				}
				else{
					print " thread [$j] | skip as already analyzed...\n";
				}
			}
		}
		if(@{$thrs}){
			foreach my $thr (@{$thrs}){
				$thr->join();
			}
		}
	}
}

END:{
	print "\n! End of script.\n\n";
}


######################################################################
#---------------------------------------------------------------------
sub Read_prev{
my ($file, $qname) = @_;

my $judge = "false";
if($file && -e $file){
	open(my $fh, "<", $file) or return $judge;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		my @A = split(/\t/, $line);
		if($A[3] && $A[3] eq $qname){
			$judge = "true";
		}
	}
	close $fh;
}

return $judge;
}


#---------------------------------------------------------------------
sub Find_flanking_hitaln{
my ($qsl, $qfasta, $qname, $dbname, $refgenome, $chrinfo, $entry, $flspan, $flsrange, $th_match, $use_rvaln, $t) = @_;

my $span0 = $entry->[3] - $entry->[2];
print " thread [$t] | [$entry->[0] ($entry->[1])] : [$entry->[2] - $entry->[3]] ($span0 bp)\n";

my @Q;
push(@Q, $entry->[0]);
push(@Q, $entry->[1]);
push(@Q, $entry->[2]);
push(@Q, $entry->[3]);
push(@Q, $entry->[4]);
push(@Q, $entry->[5]);

my $hseq = {};
my $hseqinfo = {};
my $hhitinfo = {};

if(-e $qfasta){
#	print "! reading [$file] as hash ...\n";
	open(my $fh, "<", $qfasta) or die;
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
				if($hseq->{$ID}){
#					print "! duplicated seq ID : [$ID]\n";
				}
				
				my $len = length($seq);
				$hseq->{$ID}{seq} = $seq;
				$hseq->{$ID}{len} = $len;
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
		if($hseq->{$ID}){
#			print "! duplicated seq ID : [$ID]\n";
		}
		
		my $len = length($seq);
		$hseq->{$ID}{seq} = $seq;
		$hseq->{$ID}{len} = $len;
		$total_len += $len;
		push(@SID, $ID);
	}

	my $numID = @SID;

#	print "! total [$numID] sequence ID, total [$total_len] bp\n";
}

if(-e $chrinfo){
#	print "! reading seq ID alias info [$file]...\n";
	open(my $fh, "<", $chrinfo);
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
		$hseqinfo->{seqID}{$A[0]}{$A[2]} = $A[1];
		$hseqinfo->{seqID}{$A[0]}{$B[0]} = $A[1];
		
		if(defined $A[3] && ! $hseqinfo->{alias_name}{$A[0]} && $A[3] ne '-' && $A[3] ne 'NA' && $A[3] ne 'na' && $A[3] ne '0'){
			$hseqinfo->{alias_name}{$A[0]} = $A[3];
		}
		if(defined $A[4] && ! $hseqinfo->{norder}{$A[0]} && $A[4] ne '-' && $A[4] ne 'NA' && $A[4] ne 'na' && $A[4] ne '0'){
			$hseqinfo->{norder}{$A[0]} = $A[4];
			$hseqinfo->{norder_status} = 1;
		}
	#	print "$A[0] $B[0] $A[1]\n";
		$cnt++;
	}
	close $fh;
}

if(-e $qpsl){
	open(my $fh, "<", $qpsl);
	my $cnt = 0;
	my $cnt_hit = 0;
	my $mode = "fw";
	my $j = 0;
	my $sum_bpmatch = 0;
	my $AoALN = [];
	
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		$line =~ s/\"//g;
		
		if(! $line || $line =~ /\#/){
			next;
		}
		
#		1. matches - Number of matching bases that aren't repeats.
#		2. misMatches - Number of bases that don't match.
#		3. repMatches - Number of matching bases that are part of repeats.
#		4. nCount - Number of 'N' bases.
#		5. qNumInsert - Number of inserts in query.
#		6. qBaseInsert - Number of bases inserted into query.
#		7. tNumInsert - Number of inserts in target.
#		8. tBaseInsert - Number of bases inserted into target.
#		9. strand - defined as + (forward) or - (reverse) for query strand. In mouse, a second '+' or '-' indecates genomic strand.
#		10. qName - Query sequence name.
#		11. qSize - Query sequence size.
#		12. qStart - Alignment start position in query.
#		13. qEnd - Alignment end position in query.
#		14. tName - Target sequence name.
#		15. tSize - Target sequence size.
#		16. tStart - Alignment start position in target.
#		17. tEnd - Alignment end position in target.
#		18. blockCount - Number of blocks in the alignment.
#		19. blockSizes - Comma-separated list of sizes of each block.
#		20. qStarts - Comma-separated list of start position of each block in query.
#		21. tStarts - Comma-separated list of start position of each block in target.
		
		my @L = split(/\t/, $line);
		if($L[9] =~ /scaffold/ || $L[13] =~ /scaffold/ || $L[0] < $th_match){
			next;
		}
		
		if($mode eq 'fw'){
			my $seqid9 = $L[9];
			my $seqid13 = $L[13];
			
			if(! defined $hseqinfo->{seqID}{$qname}{$L[9]} || ! defined $hseqinfo->{seqID}{$dbname}{$L[13]}){
				next;
			}
			if($hseqinfo->{seqID}{$qname}{$L[9]}){
				$seqid9 = $hseqinfo->{seqID}{$qname}{$L[9]}."\t".$L[9];
			}
			if($hseqinfo->{seqID}{$dbname}{$L[13]}){
				$seqid13 = $hseqinfo->{seqID}{$dbname}{$L[13]}."\t".$L[13];
			}
			
			my $bpmatch = $L[0];
			my $bpmismatch = $L[1];
			my $bpnnn = $L[3];
			my $qseqName = $seqid9;
			my $qSize = $L[10];
			my $qStart = $L[11];
			my $qEnd = $L[12];
			my $tseqName = $seqid13;
			my $tSize = $L[14];
			my $tStart = $L[15];
			my $tEnd = $L[16];
			my $blockCount = $L[17];
			my $blockSizes = $L[18];
			my $qStarts = $L[19];
			my $tStarts = $L[20];
			
			#-------------------------------------//
			if($L[13] eq $Q[1] || $hseqinfo->{seqID}{$dbname}{$L[13]} eq $Q[1]){		# if chr ID match
				my $judge_hit = "false";
				if($tStart <= $Q[2] && $Q[3] <= $tEnd){
					$judge_hit = "included";
				}
				elsif($Q[2] <= $tStart && $tStart <= $Q[3]){
					$judge_hit = "start";
				}
				elsif($Q[2] <= $tEnd && $tEnd <= $Q[3]){
					$judge_hit = "end";
				}
				
				my @BLK = split(/,/, $blockSizes);
				my @QS = split(/,/, $qStarts);
				my @TS = split(/,/, $tStarts);
				my $numBLK = @BLK;
				
				if($judge_hit ne 'false'){
					for(my $k = 0; $k < $numBLK; $k++){
						if($L[8] eq '+'){
							my $blk_qstart = $QS[$k];
							my $blk_qend = $QS[$k] + $BLK[$k] - 1;
							my $blk_tstart = $TS[$k];
							my $blk_tend = $TS[$k] + $BLK[$k] - 1;
							
							my $tmpl = "$Q[4]\t$Q[2]\t$Q[3]\t$qname\t$seqid9\t$blk_qstart\t$blk_qend\t$dbname\t$seqid13\t$blk_tstart\t$blk_tend\t$BLK[$k]\tFw";
							my @Elem = split(/\t/, $tmpl);
							push(@{$AoALN}, \@Elem);
						}
						elsif($use_rvaln && $L[8] eq '-'){
							my $blk_qstart = $qSize - $QS[$k] - ($BLK[$k] - 1);
							my $blk_qend = $qSize - $QS[$k];
							my $blk_tstart = $TS[$k];
							my $blk_tend = $TS[$k] + $BLK[$k] - 1;
							
							my $tmpl = "$Q[4]\t$Q[2]\t$Q[3]\t$qname\t$seqid9\t$blk_qstart\t$blk_qend\t$dbname\t$seqid13\t$blk_tstart\t$blk_tend\t$BLK[$k]\tRv";
							my @Elem = split(/\t/, $tmpl);
							push(@{$AoALN}, \@Elem);
						}
					}
					$sum_bpmatch += $bpmatch;
					$cnt++;
				}
			}
			#-------------------------------------//
		}
	}
	close $fh;
	
#	print " thread [$t] | [$cnt] hits, [$sum_bpmatch] bp total matches\n";
	
	@{$AoALN} = sort {$a->[6] <=> $b->[6]} @{$AoALN};
	my $num_elem = @{$AoALN};
	
	my $AoCand = [];
	my $prev_qstart = 0;
	my $prev_qend = 0;
	my $rl = "";
	my $each_sumbp = 0;
	for(my $i = 0; $i < $num_elem; $i++){
		my $A = $AoALN->[$i];
		my $nA = @{$A};
		
		if($i == 0){
			$rl = join("\t", @{$A})."\n";
			$each_sumbp = $A->[$nA - 1];
			$prev_qstart = $AoALN->[$i][6];
			$prev_qend = $AoALN->[$i][7];
		}
		else{
			if(abs($prev_qend - $AoALN->[$i][6]) <= $span0){
				$rl .= join("\t", @{$A})."\n";
				$each_sumbp += $A->[$nA - 2];
				$prev_qend = $AoALN->[$i][7];
			}
			else{
				my @tmp;
				push(@tmp, $rl);
				push(@tmp, $each_sumbp);
				push(@tmp, $prev_qstart);
				push(@tmp, $prev_qend);
				push(@{$AoCand}, \@tmp);
				
				$rl = join("\t", @{$A})."\n";
				$each_sumbp = $A->[$nA - 2];
				$prev_qstart = $AoALN->[$i][6];
				$prev_qend = $AoALN->[$i][7];
			}
		}
	}
	if($rl){
		my @tmp;
		push(@tmp, $rl);
		push(@tmp, $each_sumbp);
		push(@tmp, $prev_qstart);
		push(@tmp, $prev_qend);
		push(@{$AoCand}, \@tmp);
	}
	
	if(@{$AoCand}){
		@{$AoCand} = sort {$b->[1] <=> $a->[1]} @{$AoCand};
		my $num_cand = @{$AoCand};
		my $topcand = $AoCand->[0];
		my $topspan = $topcand->[3] - $topcand->[2];
		
		if($topcand->[0]){
			open(my $rfh, ">>", $entry->[5]);
			print $rfh $topcand->[0];
			close $rfh;
		}
		print "! thread [$t] | [$num_cand] candidates, top = inside [$topcand->[2] - $topcand->[3]] ($topspan bp)\n";
	}
	else{
		print "! thread [$t] | no candidate found (skip this genome)\n";
	}
}

}



