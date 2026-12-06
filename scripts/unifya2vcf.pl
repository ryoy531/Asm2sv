#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use bytes;
use Encode;
use FindBin;
use Getopt::Long;
use File::HomeDir;
use Sys::Hostname;
use lib "$FindBin::Bin/";
use Personal_asm2sv;
use Personal_settings;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "unifya2vcf.pl, version 1.02\n";
$version .= "last update: [2026\/10\/21]\n";

#print "$version\n";

#-------------------------------------------------------------------------------

my $help_command =<<"EOS";
Usage: 
  /path/to/unifya2vcf.pl -m [matcher path] -b [bgzip path] -l [datalist csv] -t [CPU thread] -o [output directory]

--list or -l          : data file list (PATH of fasta, GFF, psl, and other files)
                       *header should be "dbfasta" "dbgff" "genelist" "qfasta" "qpsl" "chralias"
                       
--vcf_base or -v      : base VCF to be integrated with Asm2sv output (e.g. output of cactus-minigraph, optional)
--thread or -t        : CPU thread number (default 16)
--partition or -p     : num of parallel job (default 1)
EOS

my $user = getpwuid($>);
my @ugroups = map { getgrgid($_) } split ' ', $);
my $wpath = getcwd();
my $script_path = $FindBin::Bin;
my $HOME = File::HomeDir->my_home;
my $host = hostname();
if($host =~ /gsc0/ || $host eq 'gsc10'){
	$host = "shiho_gsc";
}

my $bin_sub = $script_path."/sub_vcfMCa2v.pl";
my $bin_varcomb = $script_path."/sub_varcomb.pl";
if(! -e $bin_sub){
	print "! unable to find [$bin_sub], abort script...\n";
	goto END;
}
if(! -e $bin_varcomb){
	print "! unable to find [$bin_varcomb], abort script...\n";
	goto END;
}

my $bin_matcher;
my $bin_bgzip;
my $datalist;
my $basevcf;
my $rfile;
my $policy;
my $cpu;
my $npart;
my $help;
my $rdir;
my $datapath;
my $debug;

GetOptions('--list=s' => \$datalist, '--vcf_base=s' => \$basevcf, '--thread=i' => \$cpu, '--output_dir=s' => \$rdir, '--matcher=s' => \$bin_matcher, '--bgzip=s' => \$bin_bgzip, '--help' => \$help);

my $err = 0;
if(! $bin_matcher || ($bin_matcher !~ /singularity,exec/ && ! -e $bin_matcher) ){
	print "! missing --matcher path\n";
	$err++;
}
if(! $bin_bgzip || ($bin_bgzip !~ /singularity,exec/ && ! -e $bin_bgzip) ){
	print "! missing --bgzip path\n";
	$err++;
}
if(! $datalist || ! -e $datalist){
	print "! missing --list [datalist csv]\n";
	$err++;
}
if($basevcf && ! -e $basevcf){
	print "! --vcf_base specified but missing [$basevcf]...\n";
	$err++;
}
if(! $policy){
	$policy = "mergedupSVs";
}
elsif($policy ne 'mergedupSVs' && $policy ne 'all' && $policy ne 'keep_larger2'){
	$policy = "mergedupSVs";
}
if(! $cpu || $cpu =~ /\D/){
	$cpu = 24;
}
if($err > 0){
	print "$version";
	print "\n$help_command\n";
	goto END;
}

$bin_bgzip =~ s/,/ /g;

if(! $datapath || ! -e $datapath){
	$datapath = "null";
}

if(! $rdir){
	$rdir = "unified_a2svVCF_".$datalist;
	$rdir =~ s/\.tsv//;
	$rdir =~ s/\.txt//;
	$rdir =~ s/\.csv//;
}
unless(-e $rdir){
	system("mkdir $rdir");
}
#chdir $rdir;
#unless(-e "log"){
#	system("mkdir log");
#}

if(! $basevcf || ! -e $basevcf){
	print "! --vcf_base not specified\n";
	$basevcf = "./$rdir/pseudo.vcf";
	system("touch $basevcf");
}

#my $hbasesamples = Get_samples_Vcfheader($basevcf);
my ($VF, $VF_str, $err_list, $reffasta) = Personal_asm2sv::Read_datalist_forvcf($datalist, $datapath, "check");
if($err_list > 0){
	print "! missing gene-SV VCF from Asm2sv, please check each result...\n";
	goto END;
}
if(! -e $reffasta){
	print "! missing reference fasta...\n";
	goto END;
}

my $reffasta_local = CpFile($reffasta, $rdir);

my $num_VF = @{$VF};
my $list = "./".$rdir."/geneSV_list.tsv";
SAVE($list, $VF_str);

my ($hdbseq, $SID) = Open_fasta_as_hash($reffasta);
my $num_SID = @{$SID};
if(! $cpu || $cpu =~ /\D/){
	$cpu = $num_SID;
}

@{$SID} = sort {$a cmp $b} @{$SID};
my @sortedSID;
foreach my $sid (@{$SID}){
	if($sid !~ /scaffold/i && $sid !~ /mitch/i && $sid !~ /chloro/i && $sid !~ /contig/i){
		push(@sortedSID, $sid);
	}
}
foreach my $sid (@{$SID}){
	if($sid =~ /scaffold/i || $sid =~ /mitch/i || $sid =~ /chloro/i || $sid =~ /contig/i){
		push(@sortedSID, $sid);
	}
}
@{$SID} = @sortedSID;

my $rprefix = "combined_geneSV_".$num_VF."genomes";
my $rfile0 = $rprefix.".vcf";
my $prefixb = Path2pref($basevcf);

print "\n! integrating data with [$cpu] threads...\n";
my @eachRF1;
my @eachRF2;
my $d = int($num_SID / $cpu) + 1;
my $suberr = 0;
for(my $i = 0; $i < $d; $i++){
	my $p0 = $i * $cpu;
	my $p1 = ($i + 1) * $cpu;
	
	my $thrs = [];
	for(my $j = $p0; $j < $p1; $j++){
		if($SID->[$j]){
			if($SID->[$j] =~ /scaffold/i){
				if($SID->[$j] =~ /chloro/i || $SID->[$j] =~ /mitoch/i){
					next;
				}
			}
			
			my $ldir = "./".$rdir."/log";
			unless(-e $ldir){
				system("mkdir $ldir");
			}
			
			my $each_prefix = "each_multisample_".$SID->[$j];
			my $rfile1 = $ldir."/".$prefixb."_plus_".$each_prefix.".vcf";
			my $rfile2 = $ldir."/".$each_prefix.".vcf";
			my $cmd = "$bin_sub -r $reffasta -b $basevcf -l $list -s $SID->[$j] -o $each_prefix -w $rdir -m $bin_matcher -p $policy";
			my $sh = $ldir."/_batch_".$SID->[$j].".sh";
			my $logfile = $ldir."/_log_".$SID->[$j].".txt";
			
			if(! -e $rfile2 || ($prefixb ne 'pseudo' && ! -e $rfile1)){
				my $thr = threads->new(\&Batch_exec, $cmd, $sh, $logfile, $SID->[$j], $j);
				push(@{$thrs}, $thr);
				push(@eachRF1, $rfile1);
				push(@eachRF2, $rfile2);
			}
			else{
				print " thread [$j] : [$SID->[$j]], already done, skip...\n";
				push(@eachRF1, $rfile1);
				push(@eachRF2, $rfile2);
			}
		}
	}
	foreach my $thr (@{$thrs}){
		$suberr += $thr->join();
	}
}
if($suberr > 0){
	print "! abort script due to errors...\n";
	goto END;
}

if($prefixb ne 'pseudo'){
	my $rfile_combined = "./$rdir/".$prefixb."_plus_".$rprefix.".vcf";
	if(-e $rfile_combined){
		print " - once delete [$rfile_combined]\n";
		system("rm $rfile_combined");
	}

	print "\n! combine results to [$rfile_combined]...\n";
	my $nf = 0;
	foreach my $rfile1 (@eachRF1){
		if($rfile1 =~ /scaffold/i){
			if($rfile1 =~ /chloro/i || $rfile1 =~ /mitoch/i){
				next;
			}
		}
		if(-e $rfile1){
			CombineVCF($rfile1, $rfile_combined, $nf);
		}
		else{
			print "! missing [$rfile1]...\n";
		}
		$nf++;
	}
	if(-e $rfile_combined){
		my $rfile_combined_gz = $rfile_combined.".gz";
		my $cmd = "$bin_bgzip -c $rfile_combined > $rfile_combined_gz";
		print "! bgzip [$rfile_combined]...\n";
		if(system($cmd) != 0){
			print "! failed.\n";
		}
		else{
			print "! done.\n";
		}
	}
}
if($rprefix){
	my $rfile_combined2 = "./$rdir/".$rprefix.".vcf";
	if(-e $rfile_combined2){
		print " - once delete [$rfile_combined2]\n";
		system("rm $rfile_combined2");
	}
	
	print "\n! combine results to [$rfile_combined2]...\n";
	my $nf = 0;
	foreach my $rfile2 (@eachRF2){
		if($rfile2 =~ /scaffold/i){
			if($rfile2 =~ /chloro/i || $rfile2 =~ /mitoch/i){
				next;
			}
		}
		if(-e $rfile2){
			CombineVCF($rfile2, $rfile_combined2, $nf);
		}
		else{
			print "! missing [$rfile2]...\n";
		}
		$nf++;
	}
	if(-e $rfile_combined2){
		my $rfile_combined2_gz = $rfile_combined2.".gz";
		my $cmd = "$bin_bgzip -c $rfile_combined2 > $rfile_combined2_gz";
		print "! bgzip [$rfile_combined2]...\n";
		if(system($cmd) != 0){
			print "! failed.\n";
		}
		else{
			print "! done.\n";
		}
	}
}

END:{
	if($basevcf && $basevcf =~ /pseudo\.vcf/){
		Personal_settings::Rm($basevcf);
	}
#	print "\n! End of script.\n\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Fix_invalidChars{
my $ufile = shift;
my $rfile = shift;

if(-e $rfile){
	print "! [$rfile] already presents, skip...\n";
	return;
}

print "! reading [$ufile]...\n";
my $fh;
if($ufile =~ /\.gz/){
	open($fh, "gzip -dc $ufile |") or die;
}
else{
	open($fh, "<", $ufile) or die;
}

my $rl = "";
my $cnt = 0;
my $seg = 10000;
my $add = $seg;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line){
		next;
	}
	
	if($line =~ /\#/){
		$rl .= $line."\n";
	}
	else{
		my @A = split(/\t/, $line);
		my $numA = @A;
		
		$A[4] =~ s/[^ATCG]/N/g;
		$A[5] =~ s/[^ATCG]/N/g;
		$A[4] =~ tr/acgtn/ACGTN/;
		$A[5] =~ tr/acgtn/ACGTN/;
		
		$rl .= join("\t", @A)."\n";
		$cnt++;
		if($cnt == $seg){
			if($rl){
				open(my $rfh, ">>", $rfile);
				print $rfh $rl;
				close $rfh;
				$seg += $add;
				$rl = "";
			}
		}
	}
}
close $fh;

if($rl){
	open(my $rfh, ">>", $rfile);
	print $rfh $rl;
	close $rfh;
	$seg += $add;
	$rl = "";
}

print "! output [$rfile]\n";

}


#-------------------------------------------------------------------------------
sub Get_samples_Vcfheader{
my $ufile = shift;

print "! reading sample info in [$ufile]...\n";
my $fh;
if($ufile =~ /\.gz/){
	open($fh, "gzip -dc $ufile |") or die;
}
else{
	open($fh, "<", $ufile) or die;
}

my $hash = {};
my @SID;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	my @A = split(/\t/, $line);
	my $numA = @A;
	
	if($line =~ /CHROM/){
		for(my $i = 9; $i < $numA; $i++){
			$hash->{$A[$i]} = 1;
			push(@SID, $A[$i]);
		}
		last;
	}
}
close $fh;

my $num = @SID;
print "! [$num] samples found\n";
print " - [@SID]\n";

return $hash;
}


#-------------------------------------------------------------------------------
sub CpFile{
my $reffasta = shift;
my $rdir = shift;

my @D = split(/\//, $reffasta);
my $fname = pop(@D);

if(-e $reffasta && -d $rdir){
	system("cp $reffasta $rdir");
}

return $fname;
}


#--------------------------------------------------------------------------------
sub CombineVCF{
my ($file, $rfile_combined, $nf) = @_;

my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

print " - collecting data [$file]...\n";
my $rvcf = "";
my $header = "";
my $cnt = 0;
my $seg = 100000;
my $add = $seg;
my $nsave = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line){
		next;
	}
	my @A = split(/\t/, $line);
	my $numA = @A;
	if($numA < 10){
		$header .= $line."\n";
	}
	elsif($line =~ /CHROM/){
		$header .= $line."\n";
	}
	else{
#		$rvcf .= $line."\n";
		my @A = split(/\t/, $line);
		my $numA = @A;
		
		$A[4] =~ s/[^ATCG]/N/g;
		$A[5] =~ s/[^ATCG]/N/g;
		$A[4] =~ tr/acgtn/ACGTN/;
		$A[5] =~ tr/acgtn/ACGTN/;
		
		$rvcf .= join("\t", @A)."\n";
		$cnt++;
		
		if($cnt == $seg){
			if($nsave == 0 && $nf == 0){
				$rvcf = $header.$rvcf;
				open(my $rfh, ">", $rfile_combined);
				print $rfh $rvcf;
				close $rfh;
			}
			else{
				open(my $rfh, ">>", $rfile_combined);
				print $rfh $rvcf;
				close $rfh;
			}
			$rvcf = "";
			$seg += $add;
			$nsave++;
		}
	}
}
close $fh;

if($nsave == 0 && $nf == 0){
	$rvcf = $header.$rvcf;
	open(my $rfh, ">", $rfile_combined);
	print $rfh $rvcf;
	close $rfh;
}
else{
	open(my $rfh, ">>", $rfile_combined);
	print $rfh $rvcf;
	close $rfh;
}

}


#--------------------------------------------------------------------------------
sub Batch_exec{
my ($cmd, $sh, $logfile, $sid, $t) = @_;

my $err = 0;
if($cmd && $sh && $logfile){
	print " thread [$t] : $sid ...\n";
	if(system("$cmd > $logfile 2>&1") != 0){
		print " thread [$t] : failed...\n";
		$err++;
	}
	else{
		print " thread [$t] : completed.\n";
	}
}

return $err;
}


#-------------------------------------------------------------------------------
sub Open_fasta_as_hash{
my $file = shift;

print "! reading [$file]...\n";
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
				print "! duplicated seq ID : [$ID]\n";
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
	
	my $len = length($seq);
	$hash->{$ID}{seq} = $seq;
	$hash->{$ID}{len} = $len;
	$total_len += $len;
	push(@SID, $ID);
}

my $numID = @SID;

print "! reference = [$file]\n";
print " - [$numID] sequence ID, [$total_len] bp\n";

return ($hash, \@SID);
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
sub SAVE{
my $file = shift;
my $str = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	print "! output [$file]\n";
}

}


#-------------------------------------------------------------------------------
sub Path2pref{
my $file = shift;

if($file && $file ne 'null'){
	my @tmp = split(/\//, $file);
	my $n = @tmp;
	$tmp[$n - 1] =~ s/\.gvcf\.gz//;
	$tmp[$n - 1] =~ s/\.gvcf//;
	$tmp[$n - 1] =~ s/\.vcf\.gz//;
	$tmp[$n - 1] =~ s/\.vcf//;
	return $tmp[$n - 1];
}

}


