use crypto::rq::{Rq, N};
use nalgebra::DVector;
use serde::de::{SeqAccess, Visitor};
use serde::ser::SerializeStruct;
use serde::{de, Deserialize, Deserializer, Serialize, Serializer};
use std::cmp::Ordering;
use std::fmt;

pub const RQ_BYTES: usize = N as usize * size_of::<i32>();

#[derive(Clone, PartialEq, Debug, PartialOrd, Hash, Eq)]
pub struct GHProof {
    pub v: DVector<Rq>,      // v \in R_q^n
    pub w_hat: DVector<Rq>,  // w_hat \in R_q^{δ r}
    pub t_hat: DVector<Rq>,  // t_hat \in R_q^{n δ r}
    pub z: DVector<Rq>,      // z \in R_q^{δ0 m}
}

impl Ord for GHProof {
    fn cmp(&self, other: &Self) -> Ordering {
        // Helper function to compare two DVector<Rq> lexicographically
        fn compare_dvector(a: &DVector<Rq>, b: &DVector<Rq>) -> Ordering {
            // Compare lengths first
            match a.len().cmp(&b.len()) {
                Ordering::Equal => {
                    // Compare elements pairwise
                    for (a_elem, b_elem) in a.iter().zip(b.iter()) {
                        match a_elem.cmp(b_elem) {
                            Ordering::Equal => continue,
                            ord => return ord,
                        }
                    }
                    Ordering::Equal
                }
                ord => ord,
            }
        }

        // Lexicographic comparison of fields
        match compare_dvector(&self.v, &other.v) {
            Ordering::Equal => match compare_dvector(&self.w_hat, &other.w_hat) {
                Ordering::Equal => match compare_dvector(&self.t_hat, &other.t_hat) {
                    Ordering::Equal => compare_dvector(&self.z, &other.z),
                    ord => ord,
                },
                ord => ord,
            },
            ord => ord,
        }
    }
}

impl Serialize for GHProof {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut state = serializer.serialize_struct("GHProof", 4)?;
        state.serialize_field("v", &self.v.as_slice())?;
        state.serialize_field("w_hat", &self.w_hat.as_slice())?;
        state.serialize_field("t_hat", &self.t_hat.as_slice())?;
        state.serialize_field("z", &self.z.as_slice())?;
        state.end()
    }
}

impl<'de> Deserialize<'de> for GHProof {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        enum Field { V, WHat, THat, Z }

        impl<'de> Deserialize<'de> for Field {
            fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Field, D::Error> {
                struct FieldVisitor;

                impl<'de> Visitor<'de> for FieldVisitor {
                    type Value = Field;

                    fn expecting(&self, formatter: &mut fmt::Formatter) -> fmt::Result {
                        formatter.write_str("`v`, `w_hat`, `t_hat`, or `z`")
                    }

                    fn visit_str<E: de::Error>(self, value: &str) -> Result<Field, E> {
                        match value {
                            "v" => Ok(Field::V),
                            "w_hat" => Ok(Field::WHat),
                            "t_hat" => Ok(Field::THat),
                            "z" => Ok(Field::Z),
                            _ => Err(de::Error::unknown_field(value, &["v", "w_hat", "t_hat", "z"])),
                        }
                    }
                }

                deserializer.deserialize_identifier(FieldVisitor)
            }
        }

        struct GHProofVisitor;

        impl<'de> Visitor<'de> for GHProofVisitor {
            type Value = GHProof;

            fn expecting(&self, formatter: &mut fmt::Formatter) -> fmt::Result {
                formatter.write_str("struct GHProof")
            }

            fn visit_seq<V: SeqAccess<'de>>(self, mut seq: V) -> Result<GHProof, V::Error> {
                let v = seq.next_element::<Vec<Rq>>()?.ok_or_else(|| de::Error::invalid_length(0, &self))?;
                let w_hat = seq.next_element::<Vec<Rq>>()?.ok_or_else(|| de::Error::invalid_length(1, &self))?;
                let t_hat = seq.next_element::<Vec<Rq>>()?.ok_or_else(|| de::Error::invalid_length(2, &self))?;
                let z = seq.next_element::<Vec<Rq>>()?.ok_or_else(|| de::Error::invalid_length(3, &self))?;
                Ok(GHProof {
                    v: DVector::from_vec(v),
                    w_hat: DVector::from_vec(w_hat),
                    t_hat: DVector::from_vec(t_hat),
                    z: DVector::from_vec(z),
                })
            }

            fn visit_map<V: de::MapAccess<'de>>(self, mut map: V) -> Result<GHProof, V::Error> {
                let mut v = None;
                let mut w_hat = None;
                let mut t_hat = None;
                let mut z = None;
                while let Some(key) = map.next_key()? {
                    match key {
                        Field::V => {
                            if v.is_some() { return Err(de::Error::duplicate_field("v")); }
                            v = Some(map.next_value::<Vec<Rq>>()?);
                        }
                        Field::WHat => {
                            if w_hat.is_some() { return Err(de::Error::duplicate_field("w_hat")); }
                            w_hat = Some(map.next_value::<Vec<Rq>>()?);
                        }
                        Field::THat => {
                            if t_hat.is_some() { return Err(de::Error::duplicate_field("t_hat")); }
                            t_hat = Some(map.next_value::<Vec<Rq>>()?);
                        }
                        Field::Z => {
                            if z.is_some() { return Err(de::Error::duplicate_field("z")); }
                            z = Some(map.next_value::<Vec<Rq>>()?);
                        }
                    }
                }
                let v = v.ok_or_else(|| de::Error::missing_field("v"))?;
                let w_hat = w_hat.ok_or_else(|| de::Error::missing_field("w_hat"))?;
                let t_hat = t_hat.ok_or_else(|| de::Error::missing_field("t_hat"))?;
                let z = z.ok_or_else(|| de::Error::missing_field("z"))?;
                Ok(GHProof {
                    v: DVector::from_vec(v),
                    w_hat: DVector::from_vec(w_hat),
                    t_hat: DVector::from_vec(t_hat),
                    z: DVector::from_vec(z),
                })
            }
        }

        deserializer.deserialize_struct("GHProof", &["v", "w_hat", "t_hat", "z"], GHProofVisitor)
    }
}


impl GHProof {
    pub fn size_bytes(&self) -> usize {
        let rq_bytes = RQ_BYTES;

        let len_v     = self.v.len();
        let len_w     = self.w_hat.len();
        let len_t     = self.t_hat.len();
        let len_z     = self.z.len();

        (len_v + len_w + len_t + len_z) * rq_bytes
    }
}

