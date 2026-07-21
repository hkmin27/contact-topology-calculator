use contact_topology_calculator::lens_spaces::*;
use contact_topology_calculator::torus_surgery::*;
use contact_topology_calculator::fraction::Fraction;
use contact_topology_calculator::continued_fraction::*;
use contact_topology_calculator::Manifold;
use contact_topology_calculator::torus_surgery::*;

fn main() {
    // tight contact structures on lens spaces
    tight_lens_space(7, 2);
    tight_lens_space(75580129,777);
    tight_lens_space(3,1);
    tight_lens_space(5,3);
    tight_lens_space(7,5);
    tight_lens_space(9,7);
    
    tight_lens_space(7,-4);
    tight_lens_space(11,-4);
    tight_lens_space(15,-4);
    tight_lens_space(19,-4);

    println!("{:?}",Fraction::new(-7, 2).to_cf());

    let cf =  vec![3, 1, 2, 2];
    println!("{}/{}",cf.to_f().num,cf.to_f().den );


    // tight contact structures on torus knot surgeries
    // tight_torus_surgery(3, 2, 5, 1);
    // tight_torus_surgery(355,-274,-75580129,777);

    let knot = TorusSurgery::new(-3, 2, Fraction::new(-28,5));
    println!("{:?}", knot.to_seifert_fibration());

    tight_torus_surgery(3, 2, -28, 5);
}
