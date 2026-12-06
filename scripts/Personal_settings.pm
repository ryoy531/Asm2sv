package Personal_settings;
use Sys::Hostname;

#---------------------------------------------------------------------
sub Version{

my $ver = "1.74a";
my $lastupdate = "2026/10/16";
my $copyright = "R.Yano";

return ($ver, $lastupdate, $copyright);
}


#---------------------------------------------------------------------
sub Init_cmdline{
my ($host, $wpath, $outdir, $nslots) = @_;

my $tdir = "$wpath";
if(defined $outdir && $outdir ne './'){
	$tdir = "$wpath/$outdir";
}

my $cmd = "";
if(defined $host && $host eq 'shiho_gsc'){
	$cmd =<<"EOS";
#!/bin/bash
#\$ -S /bin/bash
#\$ -jc hostos_c16
#\$ -cwd
cd $tdir
EOS
}
else{
	if(! $nslots || ($nslots =~/\D/ || $nslots !~ /\d/) ){
		$nslots = 12;
	}
	
	$cmd =<<"EOS";
#!/bin/bash
#\$ -cwd
#\$ -pe smp $nslots
cd $tdir
EOS
}

return $cmd;
}


#---------------------------------------------------------------------
sub Findqueue{
my $quse = shift;
my $spnode = shift;
my $node_priority = shift;

my $host = hostname();

if(! $quse){
	$quse = "all.q-";
}

my @tmp = split(/\.q/, $quse);
if(! defined $tmp[1]){
	$quse .= "-";
}

my $ncpu_per_slot = 12;
if($quse eq 'all.q-'){
	$ncpu_per_slot = 12;
}
elsif($quse eq 'hcpu.q-'){
	$ncpu_per_slot = 64;
}

my $hash = {};
my $tmpf = "__tmp_queue_list__";
if(system("qstat -f > $tmpf 2> /dev/null") == 0){
	if($tmpf && -e $tmpf){
		open(my $fh, "<", $tmpf);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if($line && $line =~ /BIP/ && $line =~ /\@/){
				my @A = split(/\s/, $line);
				my $qname = shift(@A);
				my @B = split(/\@/, $qname);
				$qname = shift(@B);
				my $slot = 1;
				foreach my $str (@A){
					if($str =~ /\d{1,3}\/\d{1,3}\/\d{1,3}/){
						my @C = split(/\//, $str);
						$slot = pop(@C);
						if(! $slot || $slot !~ /\d/ || $slot =~ /\D/){
							$slot = 1;
						}
					}
				}
				
				if($spnode && $spnode =~ /qmaster/){
					if(! $B[0] || ($B[0] !~ /qmaster-/ && $B[0] !~ /ry-ws/) ){
						next;
					}
				}
				elsif($spnode && $spnode =~ /node/){
					if(! $B[0] || ($B[0] !~ /node-/ && $B[0] !~ /ry-ws/) ){
						next;
					}
				}
				elsif($spnode && $spnode eq 'self'){
					if(! $B[0] || $B[0] ne $host){
						next;
					}
				}
				
				if($qname =~ /$quse/){
					$hash->{quse}{list} = $qname." ";
					
					my $nvalid_proc = int($slot / $ncpu_per_slot) + 1;
					if($slot % $ncpu_per_slot == 0){
						$nvalid_proc = int($slot / $ncpu_per_slot);
					}
					
					for(my $i = 0; $i < $nvalid_proc; $i++){
						$hash->{quse}{num} += 1;
						$hash->{quse}{nq}{$qname} += 1;
	#					$hash->{quse}{xq}{$num_allq} = $qname;
	#					$num_allq++;
	#					print " - [$qname] | $B[0]\n";
					}
					if($spnode && ($spnode =~ /qmaster/ || $spnode =~ /node/ || $spnode eq 'self') ){
						print " - [$qname] | slot = [$slot] ($spnode)\n";
					}
					else{
						print " - [$qname] | slot = [$slot]\n";
					}
				}
			}
		}
		close $fh;
		
		if(defined $hash->{quse}{num}){
			my $num_allq = 0;
			my $htmp = $hash->{quse}{nq};
			my @QN = keys(%{$htmp});
			@QN = sort {$b cmp $a} @QN;
			
			if($node_priority && $node_priority =~ /node/){
				foreach my $qname (@QN){
					for(my $i = 0; $i < $hash->{quse}{num}; $i++){
						if($i < $hash->{quse}{nq}{$qname}){
			#				print " - [$num_allq] | [$qname]\n";
							$hash->{quse}{xq}{$num_allq} = $qname;
							$num_allq++;
						}
					}
				}
			}
			else{
				for(my $i = 0; $i < $hash->{quse}{num}; $i++){
					foreach my $qname (@QN){
						if($i < $hash->{quse}{nq}{$qname}){
			#				print " - [$num_allq] | [$qname]\n";
							$hash->{quse}{xq}{$num_allq} = $qname;
							$num_allq++;
						}
					}
				}
			}
		}
		system("rm $tmpf");
	}
}

return $hash;
}


#---------------------------------------------------------------------
sub Search_app2{
my ($hbin, $script_path, $HOME, $xp_wrapper, $user, $token) = @_;

my @APP = keys(%{$hbin});
@APP = sort {$a cmp $b} @APP;
my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}
if(defined $token){
	$tmp .= "_".$token;
}

if($xp_wrapper == 0){
	print "! checking PATH of required programs...\n";
}

my $hash = {};
my $happ = {};
foreach my $app (@APP){
	my $Bin = $hbin->{$app};
	foreach my $bin (@{$Bin}){
		system("find $script_path | grep $bin | grep -v '4.1.8' | grep -v singularity > $tmp 2> /dev/null");
#		if(-e "$HOME/miniconda3/bin"){
#			system("find $HOME/miniconda3/bin | grep $bin >> $tmp");
#		}
		if($app =~ /container_/ && ! -e $bin){
			if(-d "/data2/Soybean_genome/container_sif" && $script_path =~ /Soybean_genome/){
				system("find /data2/Soybean_genome/container_sif/$bin >> $tmp");
			}
			elsif(-d "/data2/Cucurbits_genome/container_sif" && $script_path =~ /Cucurbits_genome/){
				system("find /data2/Cucurbits_genome/container_sif/$bin >> $tmp");
			}
			elsif(-d "/media/localcache/singularity"){
				system("find /media/localcache/singularity/$bin >> $tmp");
			}
			elsif(-d "$script_path/singularity"){
				system("find $script_path/singularity/$bin >> $tmp");
			}
		}
		elsif($app =~ /container_/ && -e $bin){
			if(! $hash->{$bin} || ! -e $hash->{$bin}){
				$hash->{$bin} = $bin;
				next;
			}
		}
		
		open(my $fh, "<", $tmp);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			if($line){
				my @A = split(/\//, $line);
				my $numA = @A;
				if($A[$numA - 1] eq $bin){
					$hash->{$bin} = $line;
					last;
				}
			}
		}
		close $fh;
		system("rm $tmp");
		
		if(! $hash->{$bin} || ! -e $hash->{$bin}){
			system("which $bin > $tmp");
			open(my $fh, "<", $tmp);
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				
				if($line && $line =~ /$bin/i){
					$hash->{$bin} = $line;
					last;
				}
			}
			close $fh;
			system("rm $tmp");
		}
	}
	
	foreach my $bin (@{$Bin}){
		if($hash->{$bin} && -e $hash->{$bin}){
			if($bin =~ /singularity/ && $hash->{$bin} !~ /\.sif/){
				my $testcmd = "$hash->{$bin} version > $tmp";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($hash->{$bin} =~ /apptainer/i){
						$appver = "apptainer";
					}
					elsif($line && $line =~ /\d{1}\.\d{1}/i){
						my @tmp2 = split(/\./, $line);
						my $nval = @tmp2;
						if($nval >= 2 && $tmp2[0] && $tmp2[0] =~ /\d/ && $tmp2[0] !~ /\D/ && $tmp2[1] && $tmp2[1] =~ /\d/ && $tmp2[1] !~ /\D/){
							$appver = $tmp2[0].".".$tmp2[1];
						}
						elsif($nval == 1 && $tmp2[0] && $tmp2[0] =~ /\d/ && $tmp2[0] !~ /\D/){
							$appver = $tmp2[0];
						}
						else{
							$appver = 0;
						}
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				if($appver && $appver eq 'apptainer'){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] -> apptainer's singularity is not recommended\n";
					}
					$hash->{err} += 1;
				}
				elsif($appver < 3.1){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use 3.10 or later\n";
					}
					$hash->{err} += 1;
				}
				else{
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] <OK> (version $appver)\n";
					}
					$happ->{$app} = $hash->{$bin};
				}
			}
			else{
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
			}
		}
		else{
			print " NOT found [$bin], please check PATH\n";
			$happ->{err} += 1;
		}
	}
}

return $happ;
}


#---------------------------------------------------------------------
sub Search_singularity_app{
my ($hbinpath, $path_sif, $app, $wpath, $host, $HOME, $user, $token) = @_;

my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}
if(defined $token){
	$tmp .= "_".$token;
}

my $cmd = "which singularity > $tmp 2>&1";
system($cmd);

open(my $fh, "<", $tmp);
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line){
		my @A = split(/\//, $line);
		my $numA = @A;
		if($A[$numA - 1] eq 'singularity'){
#			print " [singularity] = [$line] <OK>\n";
			$hbinpath->{singularity} = $line;
			last;
		}
	}
}
close $fh;
system("rm $tmp");

if(! $hbinpath->{singularity} || ! -e $hbinpath->{singularity}){
	print " NOT found [singularity], please check PATH\n";
	$hbinpath->{err} += 1;
}
else{
	$cmd = "";
	if($app eq 'vg'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app version > $tmp 2>&1";
	}
	elsif($app eq 'bowtie2' || $app eq 'gatk' || $app eq 'hisat2' || $app eq 'stringtie' || $app eq 'minimap2' || $app eq 'sniffles' || $app eq 'matcher' || $app eq 'plink' || $app eq 'plink2' || $app eq 'vcftools' || $app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb' || $app eq 'busco' || $app eq 'miniprot' || $app eq 'cactus-pangenome'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app --version > $tmp 2>&1";
	}
	elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app --version | grep $app > $tmp 2>&1";
	}
	elsif($app eq 'gffread' || $app eq 'hisat2_extract_splice_sites.py' || $app eq 'htseq-count' || $app eq 'clustalw' || $app eq 'maf-convert'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app -h > $tmp 2>&1";
	}
	elsif($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app -version > $tmp 2>&1";
	}
	elsif($app eq 'gth'){
		$cmd = "LC_ALL=C singularity exec $path_sif /usr/local/gth-1.7.0/bin/gth -version > $tmp 2>&1";
	}
	elsif($app eq 'paftools.js'){
		$cmd = "LC_ALL=C singularity exec $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js > $tmp 2>&1";
	}
	elsif($app eq 'blat' || $app eq 'blat2hints'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app > $tmp 2>&1";
	}
	elsif($app =~ /jvarkit\.jar/){
		$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/ngstools/jvarkit.jar --version > $tmp 2>&1";
	}
	elsif($app =~ /\.jar/){
		$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app > $tmp 2>&1";
	}
	
	if($app eq 'cactus-pangenome' || $app eq 'gatk'){
		print " ...checking $app ...\n";
	}
	
	if($cmd){
		system($cmd);
		
		my $app_judge = "false";
		open(my $fh, "<", $tmp);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line){
				next;
			}
			
			if($app eq 'vg' && $line =~ /vg version/){
				$line =~ s/vg version //;
				$line =~ s/ \"Annicco\"//;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'java' && $line =~ /openjdk /){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gatk' && $line =~ /The Genome Analysis Toolkit /){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'bowtie2' && $line =~ /bowtie2-align-s version/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif bowtie2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec $path_sif bowtie2-build";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind /media $path_sif bowtie2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec $path_sif bowtie2-build";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2' && $app ne 'hisat2_extract_splice_sites.py' && $line =~ /hisat2-align-s version/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif hisat2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec $path_sif hisat2-build";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec --bind /media $path_sif hisat2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec $path_sif hisat2-build";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'stringtie' && $line =~ /2.2.2/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix' || $app eq 'matcher'){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /plink/ && $line =~ /PLINK v\d{1}.\d{1}/){
				$line =~ s/PLINK v//;
				my @tmp = split(/\s/, $line);
				$line = $tmp[0];
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'vcftools' && $line =~ /VCFtools \(\d{1,2}\.\d{1,2}\.\d{1,2}\)/){
				$line =~ s/VCFtools \(//;
				$line =~ s/\)//;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'miniprot' && $line =~ /\d{1,2}\.\d{1,2}-r\d{1,3}/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gth' && $line =~ /gth \(GenomeThreader\) 1\.7\.0/){
				$line =~ s/gth \(GenomeThreader\) //;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat' && $line =~ /blat - Standalone BLAT v\. 35x1/){
				$line =~ s/blat - Standalone BLAT v\. //;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat2hints' && $line =~ /Usage: /){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb') && ($line =~ /lastal \d{1,4}/ || $line =~ /last-split \d{1,4}/ || $line =~ /lastdb \d{1,4}/) ){
				$line =~ s/lastal //;
				$line =~ s/last-split //;
				$line =~ s/lastdb //;
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/g;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'minimap2' || $app eq 'sniffles'){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2_extract_splice_sites.py' && $line =~ /USAGE/i){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gffread' && $line =~ /USAGE/i){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'busco' && $line =~ /BUSCO \d{1}.\d{1}.\d{1}/){
				$line =~ s/BUSCO //;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cactus-pangenome' && $line =~ /9.\d{1}.\d{1}/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'htseq-count' && $line =~ /version 2\./i){
				my @tmp = split(/version /, $line);
				$line = "ver. ".$tmp[1];
				my $appmod = 'htseq_count';
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$appmod} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$appmod} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$appmod} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$appmod} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$appmod}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$appmod});
				$hbinpath->{$appmod} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb') && ($line =~ /blast\D{1}: \d{1}.\d{1,2}/ || $line =~ /makeblastdb: \d{1}.\d{1,2}/) ){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				my @tmp = split(/: /, $line);
				if($tmp[1]){
					print " [$app] = [$hbinpath->{$app}] <OK> ($tmp[1])\n";
					
					my @PD = split(/\s/, $hbinpath->{$app});
					$hbinpath->{$app} = join(",", @PD);
					
					$app_judge = "true";
					last;
				}
			}
			elsif($app eq 'clustalw' && $line =~ /CLUSTAL 2\./i){
				my @tmp = split(/ Multiple Sequence Alignments/, $line);
				$tmp[0] =~ s/CLUSTAL//gi;
				$tmp[0] =~ s/\s//g;
				$line = "ver. ".$tmp[0];
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'maf-convert' && $line =~ /Read MAF-format alignments/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'paftools.js' && $line =~ /Usage: paftools.js/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\./_/;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /media $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif /opt/miniconda3/bin/k8 /opt/miniconda3/bin/paftools.js";
					}
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /jvarkit\.jar/ && $line =~ /55ae70c49/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\.jar//;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif java -jar /usr/local/ngstools/jvarkit.jar";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/ngstools/jvarkit.jar";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /media $path_sif java -jar /usr/local/ngstools/jvarkit.jar";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/ngstools/jvarkit.jar";
					}
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /\.jar/ && $line =~ /USAGE/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-0\.38\.jar//;
				$app_prefix =~ s/\.jar//;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif java -jar /usr/local/bin/$app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /media $path_sif java -jar /usr/local/bin/$app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app";
					}
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
		}
		close $fh;
		system("rm $tmp");
		
		if($app_judge eq 'false'){
			print " NOT found [$app], please check PATH\n";
			$hbinpath->{err} += 1;
		}
	}
	else{
		print " NOT found [$app], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}

return $hbinpath;
}


#---------------------------------------------------------------------
sub CheckPresence{
my $file = shift;
my $verbose = shift;

if($file && -e $file){
	return 0;
}
else{
	if($verbose){
		print "\n! unable to find [$file]...\n";
	}
	return 1;
}

}


#---------------------------------------------------------------------
sub UsrAddr{
my $user = shift;
my $script_path = shift;

my $hash = {};
if(! $user || ! $script_path || ! -e $script_path){
	return $hash;
}

my $list = $script_path."/../sndms-usrlist.tsv";
if(! -e $list){
	return $hash;
}
else{
	open(my $fh, "<", $list) or return $hash;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line){
			my @A = split(/\t/, $line);
			if($A[0] && $A[1] && $A[1] =~ /\@/){
				$hash->{$A[0]} = $A[1];
			}
		}
	}
	close $fh;
}

return $hash;
}


#---------------------------------------------------------------------
sub Check_Rpackages_vcf2dist{
my ($hash, $path_sif, $wpath, $host, $HOME, $user) = @_;

my $src =<<"EOS";
library(vcfR)
library(poppr)
library(adegenet)
EOS

my $tmpf = "_tmp_check_R_".$user."_";
my $sh = "_tmp_check_R_".$user.".sh";
open(my $rfh, ">", $sh);
print $rfh $src;
close $rfh;

my $ex =<<"EOS";
   *****       ***   vcfR   ***       *****
   This is vcfR 1.16.0 
     browseVignettes('vcfR') # Documentation
     citation('vcfR') # Citation
   *****       *****      *****       *****

Loading required package: adegenet
Loading required package: ade4

   /// adegenet 2.1.11 is loaded ////////////

   > overview: '?adegenet'
   > tutorials/doc/questions: 'adegenetWeb()' 
   > bug reports/feature requests: adegenetIssues()


Registered S3 method overwritten by 'pegas':
  method      from
  print.amova ade4
This is poppr version 2.9.8. To get started, type package?poppr
OMP parallel support: available
EOS

my $cmd_check = "";
if($host eq 'shiho_gsc'){
	if($wpath =~ /\/data2\//){
		my @WD = split(/\//, $wpath);
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
	else{
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
}
else{
	if($wpath =~ /\/media/){
		my @WD = split(/\//, $wpath);
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec --bind /media $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
	else{
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
}

print "! checking R packages in [$path_sif]...\n";
if(system($cmd_check) == 0){
	open(my $fh, "<", $tmpf);
	my $cnt = 0;
	my $err = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line){
			if($line =~ /citation\(\'vcfR\'\)/){
				$cnt++;
			}
			elsif($line =~ /Loading required package: adegenet/){
				$cnt++;
			}
			elsif($line =~ /This is poppr version/){
				$cnt++;
			}
			elsif($line =~ /Execution halted/){
				$err++;
				last;
			}
		}
	}
	close $fh;
	
	if($err > 0){
		print " -> failed to check R packages: vcfR, adegenet, poppr\n";
		$hash->{Rscript_vanilla} = "";
		$hash->{err} = 1;
	}
	elsif($cnt == 3){
		print " -> found R packages: vcfR, adegenet, poppr <OK>\n";
		$hash->{Rscript_vanilla} =~ s/\s/,/g;
	}
	else{
		print " -> missing some R packages: vcfR, adegenet, poppr\n";
		$hash->{Rscript_vanilla} = "";
		$hash->{err} = 1;
	}
}
else{
	print " -> failed to check R packages: vcfR, adegenet, poppr\n";
	$hash->{Rscript_vanilla} = "";
	$hash->{err} = 1;
}

system("rm $sh > /dev/null 2>&1");
system("rm $tmpf > /dev/null 2>&1");

return $hash;
}


#---------------------------------------------------------------------
sub Check_Renv{
my ($hash, $path_sif, $wpath, $host, $HOME, $user) = @_;

my $src =<<"EOS";
find.package()
EOS

my $tmpf = "_tmp_check_R_".$user."_";
my $sh = "_tmp_check_R_".$user.".sh";
open(my $rfh, ">", $sh);
print $rfh $src;
close $rfh;

my $cmd_check = "";
if($host eq 'shiho_gsc'){
	if($wpath =~ /\/data2\//){
		my @WD = split(/\//, $wpath);
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
	else{
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
}
else{
	if($wpath =~ /\/media/){
		my @WD = split(/\//, $wpath);
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec --bind /media $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
	else{
		$hash->{Rscript_vanilla} = "LC_ALL=C singularity exec $path_sif Rscript --vanilla --slave";
		$cmd_check = "$hash->{Rscript_vanilla} $sh > $tmpf 2>&1";
	}
}

print "! checking R packages in [$path_sif]...\n";
if(system($cmd_check) == 0){
	open(my $fh, "<", $tmpf);
	my $cnt = 0;
	my $err = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line){
			if($line =~ /\/usr\/lib\/R\/library\/stats/){
				$cnt++;
			}
			elsif($line =~ /Execution halted/){
				$err++;
				last;
			}
		}
	}
	close $fh;
	
	if($err > 0){
		print " -> failed to check R environment\n";
		$hash->{Rscript_vanilla} = "";
		$hash->{err} = 1;
	}
	elsif($cnt == 1){
		print " -> found R environment\n";
		$hash->{Rscript_vanilla} =~ s/\s/,/g;
	}
	else{
		print " -> missing some R environment\n";
		$hash->{Rscript_vanilla} = "";
		$hash->{err} = 1;
	}
}
else{
	print " -> failed to check R environment\n";
	$hash->{Rscript_vanilla} = "";
	$hash->{err} = 1;
}

system("rm $sh > /dev/null 2>&1");
system("rm $tmpf > /dev/null 2>&1");

return $hash;
}


#---------------------------------------------------------------------
sub Read_prevsetting4refgenome{

my @F = glob("setting_*-*.txt");
if(@F){
	my $hash = {};
	foreach my $file (@F){
		open(my $fh, "<", $file);
		my $fasta;
		my $gff;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			#	 reference fasta          = [/media/ldshare/data/test/smallscale_example_bt2reseq_v1.14/Trial001_reference.fasta]
			#	 reference gff            = [/media/ldshare/data/test/smallscale_example_bt2reseq_v1.14/Trial001_reference.gff]
			
			if($line){
				my @A = split(/\=/, $line);
				if($A[0] && $A[1]){
					$A[1] =~ s/ \[//;
					$A[1] =~ s/\]//;
					my @D = split(/\//, $A[1]);
					if($A[0] =~ /reference fasta/){
						$fasta = pop(@D);
					}
					elsif($A[0] =~ /reference gff/){
						$gff = pop(@D);
					}
				}
			}
		}
		close $fh;
		
		if($fasta && $gff){
			$hash->{$fasta} = $gff;
		}
	}
	
	my @FS = keys(%{$hash});
	my $numfa = @FS;
	my $sfile = join(", ", @F);
	
	return ($FS[0], $hash->{$FS[0]}, $numfa, $sfile);
}
else{
	return ("", "", 0, "");
}

}


#---------------------------------------------------------------------
sub Find_gvcf{
my $dir = shift;
my $dtstr = shift;
my $hfastq = shift;

my $tmpf1 = "__find_gvcf1__".$dtstr;
my $tmpf2 = "__find_gvcf2__".$dtstr;
system("find $dir | grep '\.gvcf\.gz' | grep -v native_gvcf_eachseq > $tmpf1");
system("find $dir | grep '\.g\.vcf\.gz' | grep -v native_gvcf_eachseq > $tmpf2");

my @GV1;
my @GV2;
if(-e $tmpf1){
	open(my $fh, "<", $tmpf1);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line && -e $line){
			my @D = split(/\//, $line);
			my $fname = pop(@D);
			my @N = split(/\.gvcf\.gz/, $fname);
			if($N[1] && $N[1] =~ /\.tbi/){
				next;
			}
			$fname = $N[0];
			my $gvcf = join("/", @D)."/".$fname.".gvcf.gz";
			my $tbi = join("/", @D)."/".$fname.".gvcf.gz.tbi";
			if(-e $gvcf && -e $tbi){
				push(@GV1, $fname);
			}
		}
	}
	close $fh;
	system("rm $tmpf1");
}
if(-e $tmpf2){
	open(my $fh, "<", $tmpf2);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line && -e $line){
			my @D = split(/\//, $line);
			my $fname = pop(@D);
			my @N = split(/\.g\.vcf\.gz/, $fname);
			if($N[1] && $N[1] =~ /\.tbi/){
				next;
			}
			$fname = $N[0];
			my $gvcf = join("/", @D)."/".$fname.".g.vcf.gz";
			my $tbi = join("/", @D)."/".$fname.".g.vcf.gz.tbi";
			if(-e $gvcf && -e $tbi){
				push(@GV2, $fname);
			}
		}
	}
	close $fh;
	system("rm $tmpf2");
}

my @GVT;
my $num1 = @GV1;
my $num2 = @GV2;
if($num1 > 0 && $num2 > 0){
	print "! both '.gvcf.gz' and '.g.vcf.gz' present, but use the former data files...\n";
	@GVT = @GV1;
}
elsif($num1 > 0){
	@GVT = @GV1;
}
elsif($num2 > 0){
	@GVT = @GV2;
}

@GVT = sort {$a cmp $b} @GVT;
my $hsorted = {};

if($hfastq && $hfastq->{status} && $hfastq->{status} ne 'fail'){
	my $hfqdata = $hfastq->{data};
	my @I = keys(%{$hfqdata});
	@I = sort {$a <=> $b} @I;
	
	my $hrev = {};
	foreach my $i (@I){
		my $fname = $hfqdata->{$i}{ID};
		$hrev->{$fname} = $i;
	}
	
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@GVT){
		if(defined $hrev->{$fname}){
			my @tmp;
			push(@tmp, $hrev->{$fname});
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
			
			if($hrev->{$fname} > $ni){
				$ni = $hrev->{$fname};
			}
		}
	}
	foreach my $fname (@GVT){
		if(! defined $hrev->{$fname}){
			$ni++;
			my @tmp;
			push(@tmp, $ni);
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
		}
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}
else{
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@GVT){
		my @tmp;
		push(@tmp, $ni);
		push(@tmp, $fname);
		push(@{$AoG}, \@tmp);
		$ni++;
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}

return $hsorted;
}


#---------------------------------------------------------------------
sub Find_Vgvcf{
my $dir = shift;
my $dtstr = shift;
my $hfastq = shift;

my $tmpf1 = "__find_gvcf1__".$dtstr;
system("find $dir | grep '\.vgcall\.vcf\.gz' | grep -v native_gvcf_eachseq > $tmpf1");

my @GV1;
if(-e $tmpf1){
	open(my $fh, "<", $tmpf1);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line && -e $line){
			my @D = split(/\//, $line);
			my $fname = pop(@D);
			my @N = split(/\.vgcall\.vcf\.gz/, $fname);
			if($N[1] && $N[1] =~ /\.gz/){
				next;
			}
			if($fname =~ /\/\.\//){
				$fname =~ s/\/\.//;
			}
			$fname =~ s/\.vgcall\.vcf\.gz//;
			my $vcf = join("/", @D)."/".$fname.".vgcall.vcf.gz";
			if(-e $vcf){
				push(@GV1, $fname);
			}
		}
	}
	close $fh;
	system("rm $tmpf1");
}

my @GVT = @GV1;
@GVT = sort {$a cmp $b} @GVT;
my $hsorted = {};

if($hfastq && $hfastq->{status} && $hfastq->{status} ne 'fail'){
	my $hfqdata = $hfastq->{data};
	my @I = keys(%{$hfqdata});
	@I = sort {$a <=> $b} @I;
	
	my $hrev = {};
	foreach my $i (@I){
		my $fname = $hfqdata->{$i}{ID};
		$hrev->{$fname} = $i;
	}
	
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@GVT){
		if(defined $hrev->{$fname}){
			my @tmp;
			push(@tmp, $hrev->{$fname});
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
			
			if($hrev->{$fname} > $ni){
				$ni = $hrev->{$fname};
			}
		}
	}
	foreach my $fname (@GVT){
		if(! defined $hrev->{$fname}){
			$ni++;
			my @tmp;
			push(@tmp, $ni);
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
		}
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}
else{
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@GVT){
		my @tmp;
		push(@tmp, $ni);
		push(@tmp, $fname);
		push(@{$AoG}, \@tmp);
		$ni++;
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}

return $hsorted;
}


#---------------------------------------------------------------------
sub Find_snfvcf{
my $dir = shift;
my $dtstr = shift;
my $hfastq = shift;

my $tmpf1 = "__find_gvcf1__".$dtstr;
system("find $dir | grep '\.mmsnf\.snf' | grep -v native_gvcf_eachseq > $tmpf1");

my @GV1;
if(-e $tmpf1){
	open(my $fh, "<", $tmpf1);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line && -e $line){
			my @D = split(/\//, $line);
			my $fname = pop(@D);
			my @N = split(/\.mmsnf\.snf/, $fname);
			if($N[1] && $N[1] =~ /\.gz/){
				next;
			}
			if($fname =~ /\/\.\//){
				$fname =~ s/\/\.//;
			}
			$fname =~ s/\.mmsnf\.snf//;
			my $snf = join("/", @D)."/".$fname.".mmsnf.snf";
			if(-e $snf){
				push(@GV1, $fname);
			}
		}
	}
	close $fh;
	system("rm $tmpf1");
}

my @GVT = @GV1;
@GVT = sort {$a cmp $b} @GVT;
my $hsorted = {};

if($hfastq && $hfastq->{status} && $hfastq->{status} ne 'fail'){
	my $hfqdata = $hfastq->{data};
	my @I = keys(%{$hfqdata});
	@I = sort {$a <=> $b} @I;
	
	my $hrev = {};
	foreach my $i (@I){
		my $fname = $hfqdata->{$i}{ID};
		$hrev->{$fname} = $i;
	}
	
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@GVT){
		if(defined $hrev->{$fname}){
			my @tmp;
			push(@tmp, $hrev->{$fname});
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
			
			if($hrev->{$fname} > $ni){
				$ni = $hrev->{$fname};
			}
		}
	}
	foreach my $fname (@GVT){
		if(! defined $hrev->{$fname}){
			$ni++;
			my @tmp;
			push(@tmp, $ni);
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
		}
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}
else{
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@GVT){
		my @tmp;
		push(@tmp, $ni);
		push(@tmp, $fname);
		push(@{$AoG}, \@tmp);
		$ni++;
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}

return $hsorted;
}


#---------------------------------------------------------------------
sub Find_rnacount{
my $dir = shift;
my $dtstr = shift;
my $hfastq = shift;

my $tmpf1 = "__find_rnacount1__".$dtstr;
system("find $dir | grep '\.tsv' > $tmpf1");

my $hfile = {};
if(-e $tmpf1){
	open(my $fh, "<", $tmpf1);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line && -e $line){
			my @D = split(/\//, $line);
			my $fname = pop(@D);
			if($line =~ /stringtie_/ && $fname =~ /FPKM_refGFF_/){
				$fname =~ s/FPKM_refGFF_//;
				$fname =~ s/\.tsv//;
				$hfile->{$fname}{stringtie} = 1;
			}
			elsif($fname =~ /_htseq-count\.tsv/){
				$fname =~ s/_htseq-count\.tsv//;
				$hfile->{$fname}{htseq} = 1;
			}
		}
	}
	close $fh;
	system("rm $tmpf1");
}

my @CDT = keys(%{$hfile});
@CDT = sort {$a cmp $b} @CDT;
my $hsorted = {};

if($hfastq && $hfastq->{status} && $hfastq->{status} ne 'fail'){
	my $hfqdata = $hfastq->{data};
	my @I = keys(%{$hfqdata});
	@I = sort {$a <=> $b} @I;
	
	my $hrev = {};
	foreach my $i (@I){
		my $fname = $hfqdata->{$i}{ID};
		$hrev->{$fname} = $i;
	}
	
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@CDT){
		if(defined $hrev->{$fname}){
			my @tmp;
			push(@tmp, $hrev->{$fname});
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
			
			if($hrev->{$fname} > $ni){
				$ni = $hrev->{$fname};
			}
		}
	}
	foreach my $fname (@CDT){
		if(! defined $hrev->{$fname}){
			$ni++;
			my @tmp;
			push(@tmp, $ni);
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
		}
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}
else{
	my $AoG = [];
	my $ni = 0;
	foreach my $fname (@CDT){
		if($hfile->{$fname}{stringtie} && $hfile->{$fname}{htseq}){
			my @tmp;
			push(@tmp, $ni);
			push(@tmp, $fname);
			push(@{$AoG}, \@tmp);
			$ni++;
		}
		elsif(! $hfile->{$fname}{stringtie} && ! $hfile->{$fname}{htseq}){
			print " - skip [$fname] as both stringtie and htseq data are absent...\n";
		}
		elsif(! $hfile->{$fname}{stringtie}){
			print " - skip [$fname] as stringtie data is absent...\n";
		}
		elsif(! $hfile->{$fname}{htseq}){
			print " - skip [$fname] as htseq data is absent...\n";
		}
	}
	
	@{$AoG} = sort {$a->[0] <=> $b->[0]} @{$AoG};
	
	my $j = 0;
	foreach my $tmp (@{$AoG}){
		print " - $tmp->[1] <stringtie + htseq>\n";
		$hsorted->{$j}{ID} = $tmp->[1];
		$j++;
	}
}

return $hsorted;
}


#---------------------------------------------------------------------
sub Read_txtlist{
my $file = shift;

my $hash = {};
if($file && -e $file){
	open(my $fh, "<", $file) or die;
	my $i = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /\#/){
			next;
		}
		else{
			my @D = split(/\//, $line);
			my $fname = pop(@D);
			my $prefix = $fname;
			$prefix =~ s/\.fasta\.gz//;
			$prefix =~ s/\.fa\.gz//;
			$prefix =~ s/\.fasta//;
			$prefix =~ s/\.fa//;
			$hash->{$i}{ID} = $prefix;
			$hash->{$i}{file} = $line;
			
			if(! -e $line){
				$hash->{$i}{presence} = "false";
			}
			else{
				$hash->{$i}{presence} = "true";
			}
			$i++;
		}
	}
	close $fh;
}

return $hash;
}


#---------------------------------------------------------------------
sub CommonHmacKey{

my $key = "7f3a9c2e8b41d6f0a5c9e73b2d184f6c91e4a8b7c3d0f5e6a2b9c1d8e7f0a4";

return $key;
}


#---------------------------------------------------------------------
sub Getgroup{
my $user = shift;

my $hash = {};
if(defined $user){
	while (my @grp = getgrent()) {
	    my ($name, $passwd, $gid, $members) = @grp;
		
	    if ($members =~ /\b\Q$user\E\b/) {
#	        print "$name ($gid)\n";
			$hash->{$name} = 1;
	    }
	}
}

return $hash;
}


#---------------------------------------------------------------------
sub PrintExec_mlines{
my $lines = shift;

my @L = split(/\n/, $lines);
my $err = 0;
foreach my $cmd (@L){
	if($cmd){
		print "! cmd=[$cmd]\n";
		if(system($cmd) != 0){
			$err++;
			last;
		}
	}
}

return $err;
}


#---------------------------------------------------------------------
sub PrintExec{
my $cmd = shift;

if($cmd){
	$cmd =~ s/\n//;
	print "! cmd=[$cmd]\n";
	if(system($cmd) != 0){
		return 1;
	}
	else{
		return 0;
	}
}

}


#---------------------------------------------------------------------
sub BatchExec{
my ($cmd, $verbose) = @_;

if($cmd){
	$cmd =~ s/\n//;
	if($verbose){
		print $verbose;
	}
	if(system($cmd) != 0){
		print "! job failed.\n";
		return 1;
	}
	else{
		return 0;
	}
}

}


#---------------------------------------------------------------------
sub Grpestimae{
my $path = shift;
my $host = shift;

my @D = split(/\//, $path);
my $dname = "null";
if($host && $host eq 'cgrp'){
	$dname = "cgrp";
}
elsif(defined $D[2]){
	$dname = $D[2];
}

return $dname;
}


#---------------------------------------------------------------------
sub MkDir{
my $dir = shift;

if($dir && ! -d $dir){
	system("mkdir $dir");
}

}


#---------------------------------------------------------------------
sub MkDir_setpermission{
my $host = shift;
my $dir = shift;

if($dir && ! -d $dir){
	system("mkdir $dir");
	if($host && ($host eq 'shiho_gsc' || $host eq 'cgrp') ){
		system("chmod 770 $dir");
		system("chmod g+s $dir");
	}
}

}


#---------------------------------------------------------------------
sub Prefix{
my $path = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);
$fname =~ s/\.fasta\.gz//;
$fname =~ s/\.fa\.gz//;
$fname =~ s/\.gff3\.gz//;
$fname =~ s/\.gff\.gz//;
$fname =~ s/\.vcf\.gz//;
$fname =~ s/\.csv\.gz//;
$fname =~ s/\.tsv\.gz//;
$fname =~ s/\.txt\.gz//;
$fname =~ s/\.giraffe\.gbz//;
$fname =~ s/\.gbz//;
$fname =~ s/\.fasta//;
$fname =~ s/\.fa//;
$fname =~ s/\.gff3//;
$fname =~ s/\.gff//;
$fname =~ s/\.vcf//;
$fname =~ s/\.csv//;
$fname =~ s/\.tsv//;
$fname =~ s/\.txt//;

return $fname;
}


#---------------------------------------------------------------------
sub FormatPath{
my $path = shift;

my @Chars = split(//, $path);
my $lastchar = pop(@Chars);
if($lastchar && $lastchar eq '/'){
	$path = join("", @Chars);
}

return $path;
}


#---------------------------------------------------------------------
sub MkLinkpath{
my ($file, $outdir) = @_;

my $fname = $file;
if($outdir && $outdir ne 'null'){
	unless(-d $outdir){
		system("mkdir $outdir");
	}
	
	chdir $outdir;
	my @D = split(/\//, $file);
	$fname = pop(@D);
	
	if(! -e $fname){
		if(-e $file){
			system("ln -s $file ./");
		}
		elsif(-e "../$file"){
			system("ln -s ../$file ./");
		}
		elsif(-e "../../$file"){
			system("ln -s ../../$file ./");
		}
		else{
			print "! error: unable to create symlink for [$file]...\n";
			die;
		}
	}
	chdir "../";
}
else{
	my @D = split(/\//, $file);
	$fname = pop(@D);
	
	if(! -e $fname){
		if(-e $file){
			system("ln -s $file ./");
		}
		elsif(-e "../$file"){
			system("ln -s ../$file ./");
		}
		elsif(-e "../../$file"){
			system("ln -s ../../$file ./");
		}
		else{
			print "! error: unable to create symlink for [$file]...\n";
			die;
		}
	}
}

return $fname;
}


#---------------------------------------------------------------------
sub CpFile{
my $path = shift;
my $host = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);
if($path ne 'null' && ! -e $fname){
	if(-e $path){
		if($host && $host eq 'shiho_gsc'){
			system("cp -n $path ./");
		}
		else{
			system("cp --update=none $path ./");
		}
	}
	elsif(-e "../$path"){
		if($host && $host eq 'shiho_gsc'){
			system("cp -n ../$path ./");
		}
		else{
			system("cp --update=none ../$path ./");
		}
	}
	elsif(-e "../../$path"){
		if($host && $host eq 'shiho_gsc'){
			system("cp -n ../../$path ./");
		}
		else{
			system("cp --update=none ../../$path ./");
		}
	}
	else{
		print "! error: unable to copy [$path]...\n";
		die;
	}
}

return $fname;
}


#---------------------------------------------------------------------
sub LnFile{
my $path = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);
if(! -e $fname){
	if(-e $path){
		system("ln -s $path ./");
	}
	elsif(-e "../$path"){
		system("ln -s ../$path ./");
	}
	elsif(-e "../../$path"){
		system("ln -s ../../$path ./");
	}
	else{
		print "! error: unable to create symlink for [$path]...\n";
		die;
	}
}

return $fname;
}


#---------------------------------------------------------------------
sub Path2fname{
my $path = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);

return $fname;
}


#---------------------------------------------------------------------
sub RmChars{
my $outdir = shift;

if($outdir){
	$outdir =~ s/\`//g;
	$outdir =~ s/\+//g;
	$outdir =~ s/\///g;
	$outdir =~ s/\;//g;
	$outdir =~ s/\://g;
	$outdir =~ s/\^//g;
	$outdir =~ s/\\//g;
	$outdir =~ s/\#//g;
	$outdir =~ s/\&//g;
	$outdir =~ s/\%//g;
	$outdir =~ s/\$//g;
	$outdir =~ s/\=//g;
	$outdir =~ s/\!//g;
	$outdir =~ s/\~//g;
	$outdir =~ s/\@//g;
	$outdir =~ s/\[//g;
	$outdir =~ s/\]//g;
	$outdir =~ s/\(//g;
	$outdir =~ s/\)//g;
	$outdir =~ s/\'//g;
	$outdir =~ s/\"//g;
	$outdir =~ s/\*//g;
	$outdir =~ s/\|//g;
}

if($outdir){
	return $outdir;
}
else{
	return "";
}

}


#-------------------------------------------------------------------------------------------
sub Search_prevdata{
my $dir = shift;

my $tmpf = "__file_search_tmp__";
my $hash = {};
if(system("find $dir/ > $tmpf") != 0){
	return $hash;
}

if(-e $tmpf){
	print "! searching for files in [$dir]...\n";
	open(my $fh, "<", $tmpf);
	my $cnt1 = 0;
	my $cnt2 = 0;
	my $cnt3 = 0;
	my $cnt4 = 0;
	my $cnt5 = 0;
	my $cnt6 = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if($line && -e $line){
			my @D = split(/\//, $line);
			my $fname = pop(@D);
			my @P = split(/\./, $fname);
			my $ftype = pop(@P);
			
			if($ftype eq 'bam'){
				my $prefix = join(".", @P);
				$hash->{$prefix}{bam} = $line;
				$cnt1++;
			}
			elsif($ftype eq 'bai'){
				my $prefix = join(".", @P);
				$hash->{$prefix}{bai} = $line;
				$cnt2++;
			}
			elsif($ftype eq 'tbi'){
				my $prefix = join(".", @P);
				$hash->{$prefix}{bai} = $line;
				$cnt3++;
			}
			elsif($ftype eq 'gz' && $fname =~ /\.gvcf/){
				$ftype = pop(@P).".".$ftype;
				if($ftype eq 'gvcf.gz'){
					my $prefix = join(".", @P);
					$hash->{$prefix}{gvcf} = $line;
					$cnt4++;
				}
			}
			elsif($ftype eq 'txt' && $fname =~ /_log\.txt/){
				my $prefix = $fname;
				$prefix =~ s/_log\.txt//;
				$hash->{$prefix}{logf} = $line;
				$cnt5++;
			}
			elsif($ftype eq 'txt' && $fname =~ /\.coverage\.txt/){
				my $prefix = $fname;
				$prefix =~ s/\.coverage\.txt//;
				$hash->{$prefix}{cov} = $line;
				$cnt6++;
			}
		}
	}
	close $fh;
	
	system("rm $tmpf");
	
	print " - [$cnt1] bam\n";
	print " - [$cnt2] bai\n";
	print " - [$cnt3] tbi\n";
	print " - [$cnt4] gvcf\n";
	print " - [$cnt5] log\n";
	print " - [$cnt6] coverage\n";
}

return $hash;
}


#---------------------------------------------------------------------
sub Set_vgfiles{
my $file = shift;

my ($index_prefix, $index_min, $index_dist, $index_snarls, $index_gbwt, $index_vg, $index_xg) = ("", "", "", "", "", "", "");
if($file && $file ne 'null' && $file ne 'false'){
	my $fpath = $file;
	my @D = split(/\//, $file);
	$index_prefix = pop(@D);
	$index_prefix =~ s/\.giraffe\.gbz//;
	$index_prefix =~ s/\.gbz//;
	
	$index_min = join("/", @D)."/".$index_prefix.".min";
	$index_dist = join("/", @D)."/".$index_prefix.".dist";
	$index_snarls = join("/", @D)."/".$index_prefix.".snarls";
	$index_gbwt = join("/", @D)."/".$index_prefix.".gbwt";
	$index_vg = join("/", @D)."/".$index_prefix.".vg";
	$index_xg = join("/", @D)."/".$index_prefix.".xg";
}

return ($index_prefix, $index_min, $index_dist, $index_snarls, $index_gbwt, $index_vg, $index_xg);
}


#---------------------------------------------------------------------
sub Fpath{
my ($wpath, $file) = @_;

if($file && $file ne 'null' && $file ne 'false'){
	my $fpath = $file;
	my @Char = split(//, $file);
	if($Char[0] ne '/'){
		my @D = split(/\//, $file);
		my $nD = @D;
		if($D[0] eq '.'){
			my @RD;
			for(my $i = 1; $i < $nD; $i++){
				push(@RD, $D[$i]);
			}
			$fpath = $wpath."/".join("\/", @RD);
		}
		else{
			$fpath = $wpath."/".join("\/", @D);
		}
	}
	
	if(! -e $fpath){
		print "! error : unable to set full path for [$file] [$fpath]...\n";
		die;
	}
	return $fpath;
}
else{
	return $file;
}

#print " [$file] > [$fpath]\n";

}


#-------------------------------------------------------------------------------------------
sub LogSetting{
my $file = shift;
my $setting = shift;
my $stop_after_align = shift;
my $join_job = shift;
my $cpu = shift;
my $host = shift;

my($sec, $min, $hour, $day, $month, $year) = localtime;
$month = $month +1;
$year = $year + 1900;
my $datetime = sprintf("[%04s/%02s/%02s] %02s:%02s:%02s", $year, $month, $day, $hour, $min, $sec);
my $dtstr = sprintf("%04s%02s%02s-%02s%02s%02s", $year, $month, $day, $hour, $min, $sec);

my $str = "$datetime | host=[$host] cpu=[$cpu]\n\n";
$str .= $setting;

if($file){
	open(my $rfh, ">", $file);
	print $rfh $str;
	close $rfh;
	
	if(-e $file){
		system("chmod 660 $file");
	}
}

}


#---------------------------------------------------------------------
sub Set_ucurrdir{
my ($ucurrdir, $host, $default_ssdcache) = @_;

if(defined $host && defined $default_ssdcache){
	if($host eq 'shiho_gsc'){
		$ucurrdir = "true";
	}
	elsif($ucurrdir){
		$ucurrdir = "true";
	}
	else{
		if(! -d $default_ssdcache){
			print "\n! --usecurrentdir is automatically invoked as unable to find local data cache dir [$default_ssdcache]...\n";
			$ucurrdir = "true";
		}
		else{
			$ucurrdir = "false";
		}
	}
}

return $ucurrdir;
}


#---------------------------------------------------------------------
sub Set_cputh{
my $cpu = shift;
my $default = shift;
my $default_qsub = shift;
my $max = shift;
my $max_qsub = shift;
my $mode = shift;

if(! $cpu || ($cpu !~ /\d/ || $cpu =~ /\D/) ){
	if($mode && $mode eq 'qsub'){
		$cpu = $default_qsub;
	}
	else{
		$cpu = $default;
	}
}
else{
	if($mode && $mode eq 'qsub'){
		if($cpu > $max_qsub){
			$cpu = $max_qsub;
		}
		elsif($cpu < 1){
			$cpu = 1;
		}
	}
	else{
		if($cpu > $max){
			$cpu = $max;
		}
		elsif($cpu < 1){
			$cpu = 1;
		}
	}
}

return $cpu;
}


#---------------------------------------------------------------------
sub CheckStr{
my $param = shift;
my $verbose = shift;

if(! $param){
	if($verbose){
		print $verbose;
	}
	return 1;
}
else{
	return 0;
}

}


#---------------------------------------------------------------------
sub CheckDir{
my $dir = shift;
my $verbose = shift;

if(! $dir || ! -d $dir){
	if($verbose){
		print $verbose;
	}
	return 1;
}
else{
	return 0;
}

}


#---------------------------------------------------------------------
sub CheckFile{
my $file = shift;
my $verbose = shift;

if(! $file || ! -e $file){
	if($verbose){
		print $verbose;
	}
	return 1;
}
else{
	return 0;
}

}


#---------------------------------------------------------------------
sub SetTrueFalse{
my $param = shift;

if($param){
	if($param =~ /false/i){
		$param = "false";
	}
	else{
		$param = "true";
	}
}
else{
	$param = "false";
}

return $param;
}


#---------------------------------------------------------------------
sub SetNum{
my ($param, $default, $lower, $upper) = @_;

if(! $param){
	$param = $default;
}
else{
	my $tmpv = $param;
	$tmpv =~ s/\.//;
	
	if($tmpv !~ /\d/ || $tmpv =~ /\D/){
		$param = $default;
	}
	elsif(defined $lower && $param <= $lower){
		$param = $lower;
	}
	elsif(defined $upper && $param >= $upper){
		$param = $upper;
	}
}

return $param;
}


#---------------------------------------------------------------------
sub SetInt{
my ($param, $default, $lower, $upper) = @_;

if(! $param || $param !~ /\d/ || $param =~ /\D/){
	$param = $default;
}
elsif(defined $lower && $param <= $lower){
	$param = $lower;
}
elsif(defined $upper && $param >= $upper){
	$param = $upper;
}

return $param;
}


#---------------------------------------------------------------------
sub Set01{
my $param = shift;

if($param){
	$param = 1;
}
else{
	$param = 0;
}

return $param;
}


#---------------------------------------------------------------------
sub Rm{
my $file = shift;
my $verbose = shift;

if($file && -e $file){
	system("rm $file");
	
	if($verbose){
		print " - rm $file\n";
	}
}

}


#---------------------------------------------------------------------
sub Check_fastq{
my $file = shift;
my $host = shift;
my $xp_wrapper = shift;

if($xp_wrapper == 0){
	print "! checking sample fastq...\n";
}

my $hash = {};
if(! $file || ! -e $file){
	$hash->{status} = "fail";
	return $hash;
}

open(my $fh, "<", $file);
my $nrID = {};
my $cnt = 1;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	$line =~ s/\"//g;
	
	if(! $line){
		next;
	}
	elsif($line =~ /ID/ && $line =~ /directory/){
		next;
	}
	elsif($line =~ /R1\tR2/){
		next;
	}
	
	my @Char = split(//, $line);
	if($Char[0] eq '#'){
		next;
	}
	
	my @A = split(/\t/, $line);
	if(! $A[0]){
		print "\n! error : missing sample ID at line [$cnt]\n";
		$hash->{status} = "fail";
		last;
	}
	else{
		$A[0] =~ s/\s//g;
		if($nrID->{$A[0]}){
			print "\n! error : duplicated sample ID [$A[0]] at line [$nrID->{$A[0]}] [$cnt]\n";
			print "! modify [$file] to avoid overlap sample ID\n";
			$hash->{status} = "fail";
			last;
		}
	}
	if(! $A[1]){
		print "\n! error : missing directory information for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	else{
		$A[1] =~ s/\s//g;
	}
	if(! $A[2] && ! $A[3]){
		print "\n! error : missing fastq string for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	else{
		$A[2] =~ s/\s//g;
		$A[3] =~ s/\s//g;
	}
	
	my @Char1 = split(//, $A[1]);
	if(! -e $A[1]){
		print "\n! error : missing directory [$A[1]] for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	elsif($Char1[0] ne '/'){
		print "\n! error : fastq directory must be FULL path : [$A[1]] for sample [$A[0]]\n";
		$hash->{status} = "fail";
		last;
	}
	
	$nrID->{$A[0]} = $cnt;
	
#	if($host eq 'shiho_gsc' && $A[1] =~ /\/lustre\/home/){
#		$A[1] =~ s/\/lustre\/home/\/prm\/scratch\/home/;
#	}
	
	my $data_type = "NA";
	if($A[4]){
		$data_type = $A[4];
	}
	
	if($A[2] && $A[3]){
		my $nr = {};
		my @R1;
		my @R2;
		
		if($A[2]){
			my @LFq = split(/,/, $A[2]);
			foreach my $cand (@LFq){
				my $path = $A[1]."/".$cand;
				if(! $nr->{$path} && -e $path){
					push(@R1, $path);
					$nr->{$path} = 1;
				}
			}
		}
		if($A[3]){
			my @LFq = split(/,/, $A[3]);
			foreach my $cand (@LFq){
				my $path = $A[1]."/".$cand;
				if(! $nr->{$path} && -e $path){
					push(@R2, $path);
					$nr->{$path} = 1;
				}
			}
		}
		
		@R1 = sort {$a cmp $b} @R1;
		@R2 = sort {$a cmp $b} @R2;
		my $numR1 = @R1;
		my $numR2 = @R2;
		my $str_R1 = join(",", @R1);
		my $str_R2 = join(",", @R2);
		
		$hash->{data}{$cnt}{ID} = $A[0];
		if($A[3] && $A[3] ne '-'){
			if($numR1 == 0 || $numR2 == 0){
				print " [$A[0]] = R1/2 files not present (!!!!!!!! error !!!!!!!!)\n";
				print " [$A[1]] = target directory\n";
				if($numR1 == 0){
					print " -> [$str_R1]\n";
				}
				if($numR2 == 0){
					print " -> [$str_R2]\n";
				}
				
				$hash->{data}{$cnt}{status} = "fail";
				$hash->{status} = "fail";
			}
			elsif($numR1 != $numR2){
				print " [$A[0]] = R1/2 files not paired (!!!!!!!! error !!!!!!!!)\n";
				$hash->{data}{$cnt}{status} = "fail";
				$hash->{status} = "fail";
			}
			elsif($numR1 == $numR2){
				if($xp_wrapper == 0){
					print " [$A[0]] = paired-end, $data_type\n";
				}
				$hash->{data}{$cnt}{status} = "PE";
				$hash->{data}{$cnt}{R1} = $str_R1;
				$hash->{data}{$cnt}{R2} = $str_R2;
				$hash->{data}{$cnt}{data_type} = $data_type;
			}
		}
		elsif(! $A[3] || $A[3] eq '-'){
			if($numR1 == 0){
				print " [$A[0]] = read files not present (!!!!!!!! error !!!!!!!!)\n";
				print " [$A[1]] = target directory\n";
				$hash->{data}{$cnt}{status} = "fail";
				$hash->{status} = "fail";
			}
			else{
				if($xp_wrapper == 0){
					print " [$A[0]] = single-end, $data_type\n";
				}
				$hash->{data}{$cnt}{status} = "SE";
				$hash->{data}{$cnt}{R1} = $str_R1;
				$hash->{data}{$cnt}{R2} = "null";
				$hash->{data}{$cnt}{data_type} = $data_type;
			}
		}
		
		my $i = 0;
		foreach my $fq1 (@R1){
			$i++;
			if($xp_wrapper == 0){
				print "  R1 [$i/$numR1] : [$fq1]\n";
			}
		}
		$i = 0;
		foreach my $fq2 (@R2){
			$i++;
			if($xp_wrapper == 0){
				print "  R2 [$i/$numR2] : [$fq2]\n";
			}
		}
		
		if($hash->{status} && $hash->{status} eq 'fail'){
			last;
		}
	}
	elsif($A[2] && ! $A[3]){
		my @F;
		if($A[1] eq './' || $A[1] eq '.'){
			@F = glob("*");
		}
		else{
			@F = glob("$A[1]/*");
		}
		
		my $nr = {};
		my @R1;
		if($A[2] =~ /\*/){
			my $pref = $A[2];
			$pref =~ s/\*//;
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] =~ /$pref/){
					unless($nr->{$cand}){
						push(@R1, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		else{
			my $pref = $A[2];
			foreach my $cand (@F){
				my @FD = split(/\//, $cand);
				my $numFD = @FD;
				if($FD[$numFD - 1] eq $pref){
					unless($nr->{$cand}){
						push(@R1, $cand);
						$nr->{$cand} = 1;
					}
				}
			}
		}
		
		@R1 = sort {$a cmp $b} @R1;
		my $numR1 = @R1;
		my $str_R1 = join(",", @R1);
		
		$hash->{data}{$cnt}{ID} = $A[0];
		if($numR1){
			if($xp_wrapper == 0){
				print " [$A[0]] = single-end, $data_type\n";
			}
			$hash->{data}{$cnt}{status} = "SE";
			$hash->{data}{$cnt}{R1} = $str_R1;
			$hash->{data}{$cnt}{data_type} = $data_type;
		}
		
		my $i = 0;
		foreach my $fq1 (@R1){
			$i++;
			if($xp_wrapper == 0){
				print "  R1 [$i/$numR1] : [$fq1]\n";
			}
		}
	}
	$cnt++;
}
close $fh;

return $hash;
}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;
my $option = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	
	if(! $option){
		print "! output [$file]\n";
	}
}

}


#----------------------------------------------------------
sub ADD{
my $file = shift;
my $str = shift;
my $option = shift;

if($str){
	open(my $fh, ">>", $file) or die;
	print $fh $str;
	close $fh;
	
	if(! $option){
		print "! output [$file]\n";
	}
}

}


#---------------------------------------------------------------------
sub Check_lastindex{
my ($rdir, $prefixr, $xp_wrapper) = @_;

if($xp_wrapper == 0){
	print "\n! checking index files...\n";
}

my $hash = {};
$hash->{prefix} = $prefixr;
$hash->{status} = "false";

chdir $rdir;

my $q11 = "$prefixr.bck";
my $q12 = "$prefixr.des";
my $q13 = "$prefixr.prj";
my $q14 = "$prefixr.sds";
my $q15 = "$prefixr.ssp";
my $q16 = "$prefixr.suf";
my $q17 = "$prefixr.tis";

my $judge = 0;
if(-e $q11 && -e $q12 && -e $q13 && -e $q14 && -e $q15 && -e $q16 && -e $q17){
	$hash->{status} = "true";
	print "$prefixr (last-align index): <OK>\n";
}
else{
	$hash->{status} = "no_index";
	if(! -e $q11){
		print " missing [$q11] ...\n";
	}
	if(! -e $q12){
		print " missing [$q12] ...\n";
	}
	if(! -e $q13){
		print " missing [$q13] ...\n";
	}
	if(! -e $q14){
		print " missing [$q14] ...\n";
	}
	if(! -e $q15){
		print " missing [$q15] ...\n";
	}
	if(! -e $q16){
		print " missing [$q16] ...\n";
	}
	if(! -e $q17){
		print " missing [$q17] ...\n";
	}
}

chdir "../";

return $hash;
}


#---------------------------------------------------------------------
sub Check_ht2index{
my $refseq = shift;
my $gff = shift;
my $xp_wrapper = shift;

if($xp_wrapper == 0){
	print "\n! checking index files...\n";
}

my @F = split(/\//, $refseq);
my $numF = @F;
$refseq = pop(@F);
my $dir = ".";
if($numF > 1){
	$dir = join("/", @F);
}

my $hash = {};
$hash->{prefix} = $refseq;
$hash->{status} = "false";

if($refseq =~ /\.fasta\.gz/ || $refseq =~ /\.fa\.gz/){
	print "! cannot use gzip fasta..., gunzip it before running pipeline\n";
	$hash->{status} = "false";
	return $hash;
}
elsif($refseq =~ /\.fasta/){
	$hash->{prefix} =~ s/\.fasta//;
}
elsif($refseq =~ /\.fa/){
	$hash->{prefix} =~ s/\.fa//;
}

$hash->{prefix0} = $hash->{prefix};
my $idx1 = $dir."/".$hash->{prefix}.".1.ht2";
my $idx2 = $dir."/".$hash->{prefix}.".2.ht2";
my $idx3 = $dir."/".$hash->{prefix}.".3.ht2";
my $idx4 = $dir."/".$hash->{prefix}.".4.ht2";
my $idx5 = $dir."/".$hash->{prefix}.".5.ht2";
my $idx6 = $dir."/".$hash->{prefix}.".6.ht2";
my $idx7 = $dir."/".$hash->{prefix}.".7.ht2";
my $idx8 = $dir."/".$hash->{prefix}.".8.ht2";
my $fai = $dir."/".$refseq.".fai";
$hash->{prefix} = $dir."/".$hash->{prefix};

if(-e $idx1 && -e $idx2 && -e $idx3 && -e $idx4 && -e $idx5 && -e $idx6 && -e $idx7 && -e $idx8){
	if($xp_wrapper == 0){
		print " [$idx1] <OK>\n";
		print " [$idx2] <OK>\n";
		print " [$idx3] <OK>\n";
		print " [$idx4] <OK>\n";
		print " [$idx5] <OK>\n";
		print " [$idx6] <OK>\n";
		print " [$idx7] <OK>\n";
		print " [$idx8] <OK>\n";
	}
	$hash->{status} = "true";
}
else{
	$hash->{status} = "no_index";
	if(! -e $idx1){
		print " missing [$idx1] ...\n";
	}
	if(! -e $idx2){
		print " missing [$idx2] ...\n";
	}
	if(! -e $idx3){
		print " missing [$idx3] ...\n";
	}
	if(! -e $idx4){
		print " missing [$idx4] ...\n";
	}
	if(! -e $idx5){
		print " missing [$idx5] ...\n";
	}
	if(! -e $idx6){
		print " missing [$idx6] ...\n";
	}
	if(! -e $idx7){
		print " missing [$idx7] ...\n";
	}
	if(! -e $idx8){
		print " missing [$idx8] ...\n";
	}
}
if(-e $fai){
	if($xp_wrapper == 0){
		print " [$fai] <OK>\n";
	}
	$hash->{status} .= " true";
}
else{
	print " missing [$fai] ...\n";
	$hash->{status} .= " no_fai";
}

$hash->{splicesites} = "null";
if($gff ne 'null' && -e $gff){
	my @G = split(/\//, $gff);
	my $numG = @G;
	$gff = pop(@G);
	my $gffdir = ".";
	if($numG > 1){
		$gffdir = join("/", @G);
	}
	$hash->{gff_prefix} = $gff;
	
	if($gff =~ /\.gz/){
		print "! cannot use gzip Gff..., gunzip it before running pipeline\n";
		$hash->{status} = "false";
		return $hash;
	}
	elsif($gff =~ /\.gff3/){
		$hash->{gff_prefix} =~ s/\.gff3//;
	}
	elsif($gff =~ /\.gff/){
		$hash->{gff_prefix} =~ s/\.gff//;
	}

	$hash->{splicesites} = $gffdir."/".$hash->{gff_prefix}.".splicesites";
	$hash->{gtf} = $gffdir."/".$hash->{gff_prefix}.".gtf";
	
	if(-e $hash->{splicesites}){
		if($xp_wrapper == 0){
			print " [$hash->{splicesites}] <OK>\n";
		}
		$hash->{status} .= " true";
	}
	else{
		print " missing [$hash->{splicesites}] ...\n";
		$hash->{status} .= " no_splicesites";
	}
}

return $hash;
}


#---------------------------------------------------------------------
sub Check_bt2index{
my $refseq = shift;
my $xp_wrapper = shift;
my $organella = shift;
my $host = shift;
my $user = shift;
my $dir_group = shift;
my $only_faidict = shift;

if($xp_wrapper == 0){
	print "\n! checking index files...\n";
}

my $refseq0 = $refseq;
my @F = split(/\//, $refseq);
my $numF = @F;
$refseq = pop(@F);
my $dir = ".";
if($numF > 1){
	$dir = join("/", @F);
}

my $hash = {};
$hash->{prefix} = $refseq;
$hash->{status} = "false";
$hash->{organella_fasta} = "organella__".$refseq;

if($refseq =~ /\.fasta\.gz/ || $refseq =~ /\.fa\.gz/){
	print "! cannot use gzip fasta..., gunzip it before running pipeline\n";
	$hash->{status} = "false";
	return $hash;
}
elsif($refseq =~ /\.fasta/){
	$hash->{prefix} =~ s/\.fasta//;
}
elsif($refseq =~ /\.fa/){
	$hash->{prefix} =~ s/\.fa//;
}

$hash->{prefix0} = $hash->{prefix};
my $idx1 = $dir."/".$hash->{prefix}.".1.bt2";
my $idx2 = $dir."/".$hash->{prefix}.".2.bt2";
my $idx3 = $dir."/".$hash->{prefix}.".3.bt2";
my $idx4 = $dir."/".$hash->{prefix}.".4.bt2";
my $ridx1 = $dir."/".$hash->{prefix}.".rev.1.bt2";
my $ridx2 = $dir."/".$hash->{prefix}.".rev.2.bt2";
my $fai = $dir."/".$refseq.".fai";
my $dict = $dir."/".$hash->{prefix}.".dict";
$hash->{prefix} = $dir."/".$hash->{prefix};

my $cmd_chown = "chown $user".":$dir_group $hash->{prefix}"."* > /dev/null 2>&1";
my $cmd_chmod = "chmod 660 $hash->{prefix}"."* > /dev/null 2>&1";

if($host && $user && $dir_group && $user ne $dir_group && ($host eq 'shiho_gsc' || $host eq 'cgrp') ){
	system($cmd_chown);
	system($cmd_chmod);
}

if(-e $idx1 && -e $idx2 && -e $idx3 && -e $idx4 && -e $ridx1 && -e $ridx2){
	if($xp_wrapper == 0){
		print " [$idx1] <OK>\n";
		print " [$idx2] <OK>\n";
		print " [$idx3] <OK>\n";
		print " [$idx4] <OK>\n";
		print " [$ridx1] <OK>\n";
		print " [$ridx2] <OK>\n";
	}
	$hash->{status} = "true";
}
elsif(! $only_faidict){
	$hash->{status} = "no_index";
	if(! -e $idx1){
		print " missing [$idx1] ...\n";
	}
	if(! -e $idx2){
		print " missing [$idx2] ...\n";
	}
	if(! -e $idx3){
		print " missing [$idx3] ...\n";
	}
	if(! -e $idx4){
		print " missing [$idx4] ...\n";
	}
	if(! -e $ridx1){
		print " missing [$ridx1] ...\n";
	}
	if(! -e $ridx2){
		print " missing [$ridx2] ...\n";
	}
}
if(-e $fai){
	if($xp_wrapper == 0){
		print " [$fai] <OK>\n";
	}
	$hash->{status} .= " true";
}
else{
	print " missing [$fai] ...\n";
	$hash->{status} .= " no_fai";
}
if(-e $dict){
	if($xp_wrapper == 0){
		print " [$dict] <OK>\n";
	}
	$hash->{status} .= " true";
}
else{
	print " missing [$dict] ...\n";
	$hash->{status} .= " no_dict";
}

if(-e $refseq0 && $organella ne 'false' && -e $organella){
	print "\n! searching for organella seq...\n";
	my $hsid = {};
	if($refseq0){
		open(my $fh, "<", $refseq0);
		my $sid = "";
		my $seq = "";
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line){
				next;
			}
			if($line =~ /\>/){
				if($seq){
					$hsid->{$sid} = $seq;
				}
				my @A = split(/\s/, $line);
				$sid = $A[0];
				$sid =~ s/\>//;
				$seq = "";
			}
			else{
				$seq .= $line;
			}
		}
		close $fh;
		
		if($seq){
			$hsid->{$sid} = $seq;
		}
	}
	if($organella){
		open(my $fh, "<", $organella);
		my $orseq = "";
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line || $line =~ /\#/){
				next;
			}
			my @A = split(/\s/, $line);
			if(! $hsid->{$A[0]}){
				print " organella seq [$A[0]] is absent from [$refseq]...\n";
				$hash->{status} .= " na_chlmit";
			}
			else{
				my $lentmp = length($hsid->{$A[0]});
				print " - [$A[0]] | [$lentmp] bp <OK>\n";
				$orseq .= ">".$A[0]."\n".$hsid->{$A[0]}."\n";
				$hash->{organella_len} += $lentmp;
			}
		}
		close $fh;
		
		open(my $rfh, ">", $hash->{organella_fasta}) or die;
		print $rfh $orseq;
		close $rfh;
		print "! output [$hash->{organella_fasta}]\n";
	}
}
else{
	$hash->{organella_fasta} = "null";
}

return $hash;
}


#---------------------------------------------------------------------
sub Read_fasta_as_hash{
my $file = shift;

print "! reading [$file] as hash ...\n";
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

print "! total [$numID] sequence ID, total [$total_len] bp\n";

return $hash;
}


#---------------------------------------------------------------------
sub TryFindRefs{
my ($dir, $wpath) = @_;

my $rhash = {};
if($dir && -d $dir){
	print "\n! searching for file combinations...\n";
	my $hash = {};
	my @F = glob("$dir/*");
	foreach my $file (@F){
		my @D = split(/\//, $file);
		my $fname = pop(@D);
		my $prefix = $fname;
		
		if($fname =~ /\.fai/){
			next;
		}
		elsif($fname =~ /\.fa/){
			if($fname =~ /_reference\.fasta/){
				$prefix =~ s/_reference\.fasta//;
			}
			elsif($fname =~ /_reference\.fa/){
				$prefix =~ s/_reference\.fa//;
			}
			elsif($fname =~ /_pseudomol_v\d{1,2}/ && $fname =~ /\.fasta/){
				$prefix =~ s/_nuclear\.fasta//;
				$prefix =~ s/\.fasta//;
				$prefix =~ s/T2TGF//;
				my @tmp = split(/_pseudomol/, $prefix);
				if($tmp[0] && $tmp[1]){
					$prefix = $tmp[0].$tmp[1];
				}
			}
			elsif($fname =~ /_pseudomol_v\d{1,2}/ && $fname =~ /\.fa/){
				$prefix =~ s/_nuclear\.fa//;
				$prefix =~ s/\.fa//;
				$prefix =~ s/T2TGF//;
				my @tmp = split(/_pseudomol/, $prefix);
				if($tmp[0] && $tmp[1]){
					$prefix = $tmp[0].$tmp[1];
				}
			}
			
			my @C = split(//, $file);
			if($C[0] eq '/'){
				$hash->{$prefix}{fasta} = $file;
			}
			elsif(-e "$wpath/$file"){
				$hash->{$prefix}{fasta} = "$wpath/$file";
			}
			$hash->{$prefix}{fasta_name} = $fname;
		}
		elsif($fname =~ /\.gff/){
			if($fname =~ /_reference\.gff3/){
				$prefix =~ s/_reference\.gff3//;
			}
			elsif($fname =~ /_reference\.gff/){
				$prefix =~ s/_reference\.gff//;
			}
			elsif($fname =~ /_originalID\.gff3/){
				$prefix =~ s/_originalID\.gff3//;
			}
			elsif($fname =~ /_originalID\.gff/){
				$prefix =~ s/_originalID\.gff//;
			}
			
			my @C = split(//, $file);
			if($C[0] eq '/'){
				$hash->{$prefix}{gff} = $file;
			}
			elsif(-e "$wpath/$file"){
				$hash->{$prefix}{gff} = "$wpath/$file";
			}
			$hash->{$prefix}{gff_name} = $fname;
		}
	}
	
	my @PRF = keys(%{$hash});
	@PRF = sort {$a cmp $b} @PRF;
	
	my $cntq = 0;
	foreach my $prefix (@PRF){
		if($hash->{$prefix}{fasta}){
			if(! $hash->{$prefix}{gff}){
				$hash->{$prefix}{gff} = "-";
				$hash->{$prefix}{gff_name} = "-";
			}
			print " - [$prefix] | fasta=[$hash->{$prefix}{fasta_name}], gff=[$hash->{$prefix}{gff_name}]\n";
			$rhash->{list} .= "  - [$prefix] | fasta=[$hash->{$prefix}{fasta_name}], gff=[$hash->{$prefix}{gff_name}]\n";
			
			if($rhash->{query}{$prefix}){
				print " - error : duplicated entry [$prefix]...\n";
				$rhash->{err_input} = 1;
			}
			else{
				$rhash->{query}{$prefix}{fasta} = $hash->{$prefix}{fasta};
				$rhash->{query}{$prefix}{gff} = $hash->{$prefix}{gff};
				$rhash->{query}{$prefix}{i} = $cntq;
				
				$rhash->{numi}{$cntq}{fasta} = $hash->{$prefix}{fasta};
				$rhash->{numi}{$cntq}{gff} = $hash->{$prefix}{gff};
				$rhash->{numi}{$cntq}{prefix} = $prefix;
				$cntq++;
			}
		}
		elsif($hash->{$prefix}{fasta}){
			print " - [$prefix] | fasta=[$hash->{$prefix}{fasta_name}], gff=[-]\n";
		}
#		elsif($hash->{$prefix}{gff}){
#			print " - [$prefix] | fasta=[-], gff=[$hash->{$prefix}{gff_name}]\n";
#		}
	}
	$rhash->{num_genomes} = $cntq;
}

if(! $rhash->{num_genomes}){
	print "! no target found in [$dir]...\n";
	$rhash->{err_input} = 1;
}

return $rhash;
}


#---------------------------------------------------------------------
sub CheckReflist{
my ($file, $wpath, $strict) = @_;

print "\n! reading [$file] ...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
my $cntq = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line || $line =~ /qfasta,qgff,/ || $line =~ /fasta,gff,/){
		next;
	}
	my @A = split(/,/, $line);
	if($A[0] && $A[1]){
		my $err = 0;
		my $fasta = "";
		my $gff = "";
		my $prefixf = "";
		my $prefixg = "";
		my $prefix = "";
		my $markref = "false";
		
		my @CF = split(//, $A[0]);
		my @CG = split(//, $A[1]);
		
		if($A[0] !~ /\.fa/){
			print " - error : [$A[0]] not appears to be fasta...\n";
			$err++;
		}
		elsif($CF[0] eq '/' && -e $A[0]){
			$fasta = $A[0];
			my @tmp = split(/\//, $A[0]);
			$prefixf = pop(@tmp);
		}
		elsif($CF[0] ne '/' && -e "$wpath/$A[0]"){
			$fasta = "$wpath/$A[0]";
			my @tmp = split(/\//, $A[0]);
			$prefixf = pop(@tmp);
		}
		else{
			print " - error : fasta [$A[0]] is missing...\n";
			$err++;
		}
		
		if($A[1] eq 'null' || $A[1] eq '-'){
			if(! $strict){
				$gff = "null";
			}
			else{
				print " - error : missing gff for [$A[0]]...\n";
				$err++;
			}
		}
		elsif($A[1] ne 'null' && $A[1] ne '-' && $A[1] !~ /\.gff/){
			print " - error : [$A[1]] not appears to be gff...\n";
			$err++;
		}
		elsif($CG[0] eq '/' && -e $A[1]){
			$gff = $A[1];
			my @tmp = split(/\//, $A[1]);
			$prefixg = pop(@tmp);
		}
		elsif($CG[0] ne '/' && -e "$wpath/$A[1]"){
			$gff = "$wpath/$A[1]";
			my @tmp = split(/\//, $A[1]);
			$prefixg = pop(@tmp);
		}
		else{
			print " - error : gff [$A[1]] is missing...\n";
			$err++;
		}
		
		if(defined $A[2] && $A[2] ne 'null' && $A[2] ne '-'){
			$prefix = $A[2];
		}
		else{
			$prefix = $A[0];
			$prefix =~ s/\.fasta\.gz//;
			$prefix =~ s/\.fa\.gz//;
			$prefix =~ s/\.fasta//;
			$prefix =~ s/\.fa//;
			
			if($prefix =~ /_pseudomol/){
				my @tmp = split(/_pseudomol/, $prefix);
				$prefix = $tmp[0];
				$prefix =~ s/Gmax_//;
				if($tmp[1] && $tmp[1] =~ /_v\d{1,2}/){
					$prefix .= $tmp[1];
				}
			}
		}
		if($A[3] && ($A[3] =~ /ref/i || $A[3] =~ /base/i) ){
			$markref = "true";
		}
		if($err == 0){
			if(! $strict && $markref eq 'true'){
#				print " - [$prefix] | fasta=[$prefixf], gff=[$prefixg] <base-ref>\n";
				$hash->{list} .= "  - [$prefix] | fasta=[$prefixf], gff=[$prefixg] <base-ref>\n";
				$hash->{baseref} = $prefix;
			}
			else{
#				print " - [$prefix] | fasta=[$prefixf], gff=[$prefixg]\n";
				$hash->{list} .= "  - [$prefix] | fasta=[$prefixf], gff=[$prefixg]\n";
			}
			if($hash->{query}{$prefix}){
				print " - error : duplicated entry [$prefix]...\n";
				$hash->{err_input} = 1;
			}
			else{
				$hash->{query}{$prefix}{markref} = $markref;
				$hash->{query}{$prefix}{fasta} = $fasta;
				$hash->{query}{$prefix}{gff} = $gff;
				$hash->{query}{$prefix}{i} = $cntq;
				
				$hash->{numi}{$cntq}{markref} = $markref;
				$hash->{numi}{$cntq}{fasta} = $fasta;
				$hash->{numi}{$cntq}{gff} = $gff;
				$hash->{numi}{$cntq}{prefix} = $prefix;
				$cntq++;
			}
		}
		else{
			$hash->{err_input} = 1;
		}
	}
}
close $fh;

if(! $strict && ! $hash->{baseref}){
	print " - error : missing base reference genome...\n";
	$hash->{err_input} = 1;
}
$hash->{num_genomes} = $cntq;

return $hash;
}


#---------------------------------------------------------------------
sub Read_buscolog{
my $prefix = shift;
my $file = shift;

#print "! reading [$file]...\n";
open(my $fh, "<", $file);
my $r = "";
my $name = "";
my $val0 = 0;
my $val1 = 0;
my $val2 = 0;
my $val3 = 0;
my $val4 = 0;
my $val5 = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if(! $line){
		next;
	}
	elsif($line =~ /input fasta/){
		my @A = split(/selected_predict_orf_/, $line);
		$A[1] =~ s/\.fasta//;
		$A[1] =~ s/\]//;
		$name = $A[1];
	}
	elsif($line =~ /Complete BUSCOs/){
		my @A = split(/Complete BUSCOs/, $line);
		$A[0] =~ s/\s//g;
		$A[0] =~ s/\|//;
		$val0 = $A[0];
#		print "$name $A[0]\n";
	}
	elsif($line =~ /Complete and single-copy BUSCOs/){
		my @A = split(/Complete and single-copy BUSCOs/, $line);
		$A[0] =~ s/\s//g;
		$A[0] =~ s/\|//;
		$val1 = $A[0];
#		print "$name $A[0]\n";
	}
	elsif($line =~ /Complete and duplicated BUSCOs/){
		my @A = split(/Complete and duplicated BUSCOs/, $line);
		$A[0] =~ s/\s//g;
		$A[0] =~ s/\|//;
		$val2 = $A[0];
#		print "$name $A[0]\n";
	}
	elsif($line =~ /Fragmented BUSCOs/){
		my @A = split(/Fragmented BUSCOs/, $line);
		$A[0] =~ s/\s//g;
		$A[0] =~ s/\|//;
		$val3 = $A[0];
#		print "$name $A[0]\n";
	}
	elsif($line =~ /Missing BUSCOs/){
		my @A = split(/Missing BUSCOs/, $line);
		$A[0] =~ s/\s//g;
		$A[0] =~ s/\|//;
		$val4 = $A[0];
#		print "$name $A[0]\n";
	}
	elsif($line =~ /Total BUSCO groups searched /){
		my @A = split(/Total BUSCO groups searched /, $line);
		$A[0] =~ s/\s//g;
		$A[0] =~ s/\|//;
		$val5 = $A[0];
#		print "$name $A[0]\n";
	}
}
close $fh;

my $pcntC = "n.a.";
my $strC = "n.a.";
if($val0 > 0 && $val5 > 0){
	$pcntC = sprintf("%.1f", $val0 / $val5 * 100);
	$strC = "$val0 ($pcntC)";
}

$r = "$prefix\t$val0\t$val1\t$val2\t$val3\t$val4\t$val5\t$pcntC\t$strC\n";

return $r;
}


#-------------------------------------------------------------------------------
sub Cp_and_check{
my ($md5sum, $file, $tdir) = @_;

my $err = 0;
my @D = split(/\//, $file);
my $fname = pop(@D);
my $dstf = $tdir."/".$fname;
if(! -e $dstf){
	if(system("cp --update=none $file $tdir/") != 0){
		print "! copy $file to $tdir/ failed.\n";
		return 0;
	}
	system("chmod 770 $dstf");
	
	my $tmpf = "__tmp_md5sum__".$fname;
	system("$md5sum $file > $tmpf");
	system("$md5sum $dstf >> $tmpf");
	
	if(-e $tmpf){
		open(my $fh, "<", $tmpf);
		my $hash = {};
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line){
				next;
			}
			my @A = split(/\s/, $line);
			my $numA = @A;
			if($A[0]){
				$hash->{$A[0]} = 1;
			}
		}
		close $fh;
		
		system("rm $tmpf");
		
		my @Ks = keys(%{$hash});
		my $nkey = @Ks;
		if($nkey != 1){
			print "! unmatched md5sum | $file | $dstf | @Ks\n";
			$err++;
		}
		else{
			print "! matched md5sum | $file | $dstf | $Ks[0] <OK>\n";
		}
	}
}
else{
	print "! [$dstf] already presents, skip file copy...\n";
}

return $err;
}


#---------------------------------------------------------------------
sub Check_script_permission{
my $path = shift;
my $HOME = shift;
my $user = shift;

my $judge = 0;
my $tmp = "__tmp_cnDB_".$user."__";
#my $tmp = "$HOME/__tmp_cnDB";
system("ls -all $path > $tmp 2> /dev/null");
system("ls -all $path/scripts >> $tmp 2> /dev/null");
system("ls -all $path/bin >> $tmp 2> /dev/null");

unless(-e $tmp){
	print "\n! error : you don't have write permission in the current directory ...\n";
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
		elsif($file =~ /\.pl/ || $file =~ /\.pm/ || $file =~ /bt2_batch/){
			if(-e "$path/$file"){
				$file = "$path/$file";
			}
			elsif(-e "$path/scripts/$file"){
				$file = "$path/scripts/$file";
			}
			
			if($permission !~ /-..x..x..x/ && $permission !~ /-..x....../){
				print "\n! error : change file permissions to executable : [$file ($permission)] ...\n";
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


#---------------------------------------------------------------------
sub Judge_presence{
my ($mode, $prefix1, $outdir, $dir2, $dir3, $file1) = @_;

my $judge = "false";
my $str = "";
if($mode eq 'bt2combine'){
	if(-d $dir2 && -d $outdir){
		my @F;
		$F[0] = $outdir."/$dir2/".$prefix1.".vcf.gz";
		$F[1] = $outdir."/$dir2/".$prefix1.".lowConf.vcf.gz";
		$F[2] = $outdir."/$dir2/".$prefix1.".snpEff.vcf.gz";
	#	$F[3] = $outdir."/$dir2/".$prefix1.".biallele.vcf.gz";
	#	$F[4] = $outdir."/$dir2/".$prefix1.".ltet3ALT.vcf.gz";
		my @D = glob("$outdir/$dir3/IGM*.csv.gz");
		
		my $numD = @D;
		my $numf = @F;
		my $nump = 0;
		foreach my $file (@F){
			if(defined $file && -e $file){
				$nump++;
			}
		}
		if($numD > 0 && $numf == $nump){
			$str .= " - $F[0]\n";
			$str .= " - $F[1]\n";
			$str .= " - $F[2]\n";
			$str .= " - [$numD] IGM files\n";
			$judge = "present";
		}
	}
}
elsif($mode eq 'bt2subfilt'){
	if(-d $outdir){
		my @F = glob("$outdir/$prefix1*_variants_in_IGM.vcf.gz");
		my @C = glob("$outdir/$prefix1*_variants_in_IGM.vcf.csv.gz");
		my @D = glob("$outdir/$dir3/rev_*_$prefix1*.gz");
		my @A = glob("$outdir/$dir2/blastP_db-TAIR10_q-*_tophit_with_TAIR10annotation.txt");
		
		my $numD = @D;
		my $numf = @F;
		my $numc = @C;
		my $numa = @A;
		my $nump1 = 0;
		my $nump2 = 0;
		my $nump3 = 0;
		foreach my $file (@F){
			if(defined $file && -e $file){
				$nump1++;
			}
		}
		foreach my $file (@C){
			if(defined $file && -e $file){
				$nump2++;
			}
		}
		foreach my $file (@A){
			if(defined $file && -e $file){
				$nump3++;
			}
		}
		if($numD == 8 && $numf == $nump1 && $numc == $nump2 && $numa == $nump3 && $numf > 0 && $numc > 0){
			$str .= " - [$numf] $prefix1*vcf.gz\n";
			$str .= " - [$numc] $prefix1*vcf.csv.gz\n";
			$str .= " - [$numa] gene annotation file\n";
			$str .= " - [$numD] rev files\n";
			$judge = "present";
		}
	}
}
elsif($mode eq 'vcf2dist' && defined $file1){
	if(-d $outdir){
		my @F;
		$F[0] = $outdir."/".$prefix1.".SNP.selection.recode.vcf.gz";
		$F[1] = $outdir."/"."distance_".$prefix1."samples.csv";
		$F[2] = $outdir."/"."taxa_info.csv";
		$F[3] = "$outdir/$file1";
		
		my $numf = @F;
		my $nump1 = 0;
		foreach my $file (@F){
			if(defined $file && -e $file){
				$nump1++;
			}
		}
		
		if(-e $F[3]){
			open(my $fh, "<", $F[3]);
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				if($line && $line =~ /\! all done\./ && $numf == $nump1){
					$str .= " - $F[0]\n";
					$str .= " - $F[1]\n";
					$str .= " - $F[2]\n";
					$str .= " - $F[3]\n";
					$judge = "present";
					last;
				}
			}
			close $fh;
		}
	}
}
elsif($mode eq 'vgcombine'){
	if(-d $dir2 && -d $outdir){
		my @F;
		$F[0] = $outdir."/$dir2/".$prefix1.".vcf.gz";
	#	$F[1] = $outdir."/$dir2/".$prefix1.".lowConf.vcf.gz";
	#	$F[2] = $outdir."/$dir2/".$prefix1.".snpEff.vcf.gz";
	#	$F[3] = $outdir."/$dir2/".$prefix1.".biallele.vcf.gz";
	#	$F[4] = $outdir."/$dir2/".$prefix1.".ltet3ALT.vcf.gz";
		my @D = glob("$outdir/$dir3/IGM*.csv.gz");
		
		my $numD = @D;
		my $numf = @F;
		my $nump = 0;
		foreach my $file (@F){
			if(defined $file && -e $file){
				$nump++;
			}
		}
		if($numD > 0 && $numf == $nump){
			$str .= " - $F[0]\n";
	#		$str .= " - $F[1]\n";
	#		$str .= " - $F[2]\n";
			$str .= " - [$numD] IGM files\n";
			$judge = "present";
		}
	}
}

return ($judge, $str);
}


#---------------------------------------------------------------------------------------
sub Get_numsample_vcf{
my $vcf = shift;

my $fh;
if($vcf =~ /\.gz/){
	open($fh, "gzip -dc $vcf |") or goto END;
}
else{
	open($fh, "<", $vcf) or goto END;
}
my $nsample;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line){
		next;
	}
	
	my @A = split(/\t/, $line);
	my $numA = @A;
	if($line =~ /\#CHROM/){
		my @ID;
		for(my $i = 9; $i < $numA; $i++){
			push(@ID, "$A[$i],NA");
		}
		my $list = join("\n", @ID);
		
		$nsample = $numA - 9;
		last;
	}
}

return $nsample;
}


#---------------------------------------------------------------------
sub GetHash_organellaseq{
my $refseq = shift;

my @D = split(/\//, $refseq);
my $nD = @D;
$refseq = $D[$nD - 1];

# ここにあるリファレンスゲノムとseqIDはオルガネラゲノムとして扱う. パイプライン実行時に --chlmit を指定していなくても、自動的に設定する.
# 2025/6/12 更新

my $list =<<"EOS";
Gmax_Enrei_pseudomol_v3.31.fasta	Enrei331_scaffold_chloroplast1
Gmax_Enrei_pseudomol_v3.31.fasta	Enrei331_scaffold_chloroplast2
Gmax_Enrei_pseudomol_v3.31.fasta	Enrei331_scaffold_mitochondria
Gmax_508_v4.0_plusMC.fasta	NC_007942.1
Gmax_508_v4.0_plusMC.fasta	NC_020455.1
EOS

my $hash = {};
$hash->{status} = "false";
my $orgs = "";
my @L = split(/\n/, $list);
foreach my $l (@L){
	my @A = split(/\t/, $l);
	if($A[0] && $A[1] && $A[0] eq $refseq){
		$orgs .= $A[1]."\n";
		$hash->{status} = "true";
	}
}

if($hash->{status} eq 'true'){
	my $rfile = "list_organella_seqID__bt2pipeline.txt";
	open(my $rfh, ">", $rfile);
	print $rfh $orgs;
	close $rfh;
	$hash->{list} = $rfile;
}

return $hash;
}

1
