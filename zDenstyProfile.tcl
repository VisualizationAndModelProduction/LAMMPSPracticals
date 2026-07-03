# Number density profile along z
# Averaged over last 10 frames

set dz 1.0

set mol top
set nframes [molinfo $mol get numframes]

set first [expr {$nframes - 10}]
set last  [expr {$nframes - 1}]

# Box dimensions from final frame
molinfo $mol set frame $last
set a [molinfo $mol get a]
set b [molinfo $mol get b]
set c [molinfo $mol get c]

set area [expr {$a*$b}]
set nbins [expr {int($c/$dz)}]

for {set i 0} {$i < $nbins} {incr i} {
    set waterO($i) 0
    set octO($i) 0
    set octC($i) 0
}

for {set frame $first} {$frame <= $last} {incr frame} {

    # ----- water oxygen -----
    set sel [atomselect $mol "name OW" frame $frame]
    foreach z [$sel get z] {
        set bin [expr {int($z/$dz)}]
        if {$bin >= 0 && $bin < $nbins} {
            incr waterO($bin)
        }
    }
    $sel delete

    # ----- octanol oxygen -----
    set sel [atomselect $mol "resname OCT and name O08" frame $frame]
    foreach z [$sel get z] {
        set bin [expr {int($z/$dz)}]
        if {$bin >= 0 && $bin < $nbins} {
            incr octO($bin)
        }
    }
    $sel delete

    # ----- octanol carbons -----
    set sel [atomselect $mol "resname OCT and element C" frame $frame]
    foreach z [$sel get z] {
        set bin [expr {int($z/$dz)}]
        if {$bin >= 0 && $bin < $nbins} {
            incr octC($bin)
        }
    }
    $sel delete
}

set navg [expr {$last-$first+1}]

set fp [open density_z.dat w]

puts $fp "# z(A) waterO octanolO octanolC"

for {set i 0} {$i < $nbins} {incr i} {

    set zmid [expr {($i+0.5)*$dz}]
    set vol [expr {$area*$dz}]

    set rhoW [expr {$waterO($i)/double($navg)/$vol}]
    set rhoO [expr {$octO($i)/double($navg)/$vol}]
    set rhoC [expr {$octC($i)/double($navg)/$vol}]

    puts $fp "$zmid $rhoW $rhoO $rhoC"
}

close $fp

puts "Wrote density_z.dat"

