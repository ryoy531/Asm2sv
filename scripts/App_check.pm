package App_check;

#---------------------------------------------------------------------
sub Search_app2{
my ($hbin, $script_path, $HOME, $xp_wrapper, $user) = @_;

my @APP = keys(%{$hbin});
@APP = sort {$a cmp $b} @APP;
my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}

if($xp_wrapper == 0){
	print "! checking PATH of required programs...\n";
}

my $hash = {};
my $happ = {};
foreach my $app (@APP){
	my $Bin = $hbin->{$app};
	foreach my $bin (@{$Bin}){
		system("find $script_path | grep $bin | grep -v '4.1.8' > $tmp");
#		if(-e "$HOME/miniconda3/bin"){
#			system("find $HOME/miniconda3/bin | grep $bin >> $tmp");
#		}
		if($app =~ /container_/){
			if(-d "/data2/Soybean_genome/container_sif"){
				system("find /data2/Soybean_genome/container_sif/$bin >> $tmp");
			}
			elsif(-d "/media/data3/singularity"){
				system("find /media/data3/singularity/$bin >> $tmp");
			}
			elsif(-d "/media/ssdr0/analysis/singularity"){
				system("find /media/ssdr0/analysis/singularity/$bin >> $tmp");
			}
			elsif(-d "/media/nvmer/analysis/singularity"){
				system("find /media/nvmer/analysis/singularity/$bin >> $tmp");
			}
			elsif(-d "/media/hdd0/container_sif"){
				system("find /media/hdd0/container_sif/$bin >> $tmp");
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
			if($bin !~ /bowtie2/ && $bin !~ /samtools/ && $bin !~ /gatk/){
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
			}
			elsif($bin =~ /custom/){
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
			}
			elsif($bin =~ /bowtie2/){
				my $testcmd = "$hash->{$bin} --version > $tmp";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /bowtie2-align-s version /i){
						my @tmp2 = split(/bowtie2-align-s version /, $line);
						my @tmp3 = split(/\./, $tmp2[1]);
						$appver = shift(@tmp3);
						$appver .= ".".join("", @tmp3);
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				my @F = split(/\//, $hash->{$bin});
				my $numF = @F;
				$F[$numF - 1] = "bowtie2-build";
				$happ->{bt2build} = join("/", @F);
				unless(-e $happ->{bt2build}){
					$happ->{bt2build} = "bowtie2-build";
				}
				
				if($appver < 2.34){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver2.34 or later\n";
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
			elsif($bin =~ /samtools/){
				my $testcmd = "$hash->{$bin} --version > $tmp 2>&1";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /samtools /i){
						my @tmp2 = split(/samtools /, $line);
						$appver = $tmp2[1];
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				my @tmp = split(/\./, $appver);
				my $ntmp = @tmp;
				my @tmp2;
				for(my $i = 0; $i <= 1; $i++){
					push(@tmp2, $tmp[$i]);
				}
				$appver = join(".", @tmp2);
				
				if($appver < 1.10){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver1.10 or later\n";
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
			elsif($bin =~ /gatk/){
				my $testcmd1 = "$hash->{$bin} --version > $tmp 2>&1";
				my $tmp_bin = $hash->{$bin};
				$tmp_bin =~ s/gatk-4.6.1.0\/gatk/gatk-4.6.1.0\/gatk-package-4.6.1.0-local.jar/;
				my $testcmd2 = "$HOME/miniconda3/bin/java -jar $tmp_bin --version >> $tmp 2>&1";
				system($testcmd1);
				system($testcmd2);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /The Genome Analysis Toolkit/i){
						my @tmp2 = split(/v/, $line);
						my @tmp3 = split(/\./, $tmp2[1]);
						$appver = shift(@tmp3);
						$appver .= ".".join("", @tmp3);
					}
				}
				close $fh;
				system("rm $tmp");
				
				if($appver < 4.1){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver4.1 or later\n";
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
my ($hbinpath, $path_sif, $app, $wpath, $host, $HOME, $user) = @_;

my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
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
	elsif($app eq 'bowtie2' || $app eq 'gatk' || $app eq 'hisat2' || $app eq 'stringtie' || $app eq 'minimap2' || $app eq 'sniffles' || $app eq 'matcher'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app --version > $tmp 2>&1";
	}
	elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app --version | grep $app > $tmp 2>&1";
	}
	elsif($app eq 'gffread' || $app eq 'hisat2_extract_splice_sites.py' || $app eq 'htseq-count'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app -h > $tmp 2>&1";
	}
	elsif($app =~ /\.jar/){
		$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app > $tmp 2>&1";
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
				$hbinpath->{$app} = join(" ", @PD);
				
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

1
