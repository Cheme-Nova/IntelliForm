-- ChemeNova Supplier Portal — Supabase setup
-- Run once in Supabase → SQL Editor → New query → Run.
-- Safe to re-run: every statement is idempotent.
--
-- Model
--   suppliers          one row per supplier company, linked to a Supabase Auth user
--   supplier_listings  ingredient listings owned by an approved supplier
--
-- Lifecycle
--   1. Supplier applies on chemenova.com/suppliers → Auth account + suppliers row (status = pending)
--   2. Admin sets status = 'approved' in Table Editor → suppliers
--   3. Supplier signs in at chemenova.com/suppliers/portal and manages listings
--
-- Security
--   Row-level security: a supplier can only read/update its own row and, once approved,
--   only its own listings. Status/approval fields can only be changed by an admin
--   (Table Editor or the service role); the guard trigger silently keeps them for suppliers.

-- ── Tables ──────────────────────────────────────────────────────────────────
create table if not exists public.suppliers (
  id             uuid primary key default gen_random_uuid(),
  user_id        uuid not null unique references auth.users(id) on delete cascade,
  company_name   text not null check (char_length(company_name) between 2 and 200),
  contact_email  text not null,
  country        text not null check (char_length(country) between 2 and 100),
  website        text check (website is null or char_length(website) <= 300),
  platforms      text[] not null default '{}',
  certifications text[] not null default '{}',
  description    text not null default '' check (char_length(description) <= 4000),
  status         text not null default 'pending'
                 check (status in ('pending', 'approved', 'rejected', 'suspended')),
  created_at     timestamptz not null default now(),
  approved_at    timestamptz
);

create table if not exists public.supplier_listings (
  id              uuid primary key default gen_random_uuid(),
  supplier_id     uuid not null references public.suppliers(id) on delete cascade,
  ingredient_name text not null check (char_length(ingredient_name) between 1 and 200),
  price_per_kg    numeric(12, 2) not null check (price_per_kg > 0),
  currency        text not null default 'USD' check (char_length(currency) = 3),
  moq_kg          numeric(12, 2) not null default 25 check (moq_kg > 0),
  lead_time_days  integer not null default 14 check (lead_time_days between 1 and 365),
  availability    text not null default 'in_stock'
                  check (availability in ('in_stock', 'limited', 'out_of_stock')),
  certifications  text[] not null default '{}',
  valid_until     date,
  created_at      timestamptz not null default now(),
  updated_at      timestamptz not null default now()
);

create index if not exists supplier_listings_supplier_idx on public.supplier_listings (supplier_id);
create index if not exists supplier_listings_ingredient_idx on public.supplier_listings (lower(ingredient_name));
create index if not exists suppliers_status_idx on public.suppliers (status);

-- ── Guard: suppliers cannot change their own status, owner or email ─────────
create or replace function public.suppliers_guard()
returns trigger
language plpgsql
set search_path = public
as $$
declare
  caller_role text := coalesce(auth.jwt() ->> 'role', '');
begin
  if caller_role in ('authenticated', 'anon') then
    if tg_op = 'INSERT' then
      new.status        := 'pending';
      new.approved_at   := null;
      new.user_id       := auth.uid();
      new.contact_email := coalesce(auth.jwt() ->> 'email', new.contact_email);
      new.created_at    := now();
    else
      new.id            := old.id;
      new.status        := old.status;
      new.approved_at   := old.approved_at;
      new.user_id       := old.user_id;
      new.contact_email := old.contact_email;
      new.created_at    := old.created_at;
    end if;
  elsif new.status = 'approved'
        and (tg_op = 'INSERT' or old.status is distinct from 'approved') then
    new.approved_at := now();
  end if;
  return new;
end;
$$;

drop trigger if exists suppliers_guard on public.suppliers;
create trigger suppliers_guard
  before insert or update on public.suppliers
  for each row execute function public.suppliers_guard();

create or replace function public.supplier_listings_touch()
returns trigger
language plpgsql
set search_path = public
as $$
begin
  new.updated_at := now();
  if tg_op = 'UPDATE' then
    new.created_at := old.created_at;
  end if;
  return new;
end;
$$;

drop trigger if exists supplier_listings_touch on public.supplier_listings;
create trigger supplier_listings_touch
  before insert or update on public.supplier_listings
  for each row execute function public.supplier_listings_touch();

-- ── Create the supplier row when an applicant signs up ──────────────────────
-- The apply form passes the application as user metadata (supplier_application).
-- Sign-ups without that metadata (e.g. IntelliForm app users) are ignored, and any
-- error here is caught so it can never block a sign-up.
create or replace function public.handle_new_supplier_user()
returns trigger
language plpgsql
security definer
set search_path = public
as $$
declare
  app jsonb := new.raw_user_meta_data -> 'supplier_application';
begin
  if app is null then
    return new;
  end if;
  begin
    insert into public.suppliers
      (user_id, company_name, contact_email, country, website, platforms, certifications, description)
    values (
      new.id,
      left(coalesce(app ->> 'company_name', ''), 200),
      new.email,
      left(coalesce(app ->> 'country', ''), 100),
      nullif(left(coalesce(app ->> 'website', ''), 300), ''),
      coalesce(array(select jsonb_array_elements_text(app -> 'platforms')), '{}'),
      coalesce(array(select jsonb_array_elements_text(app -> 'certifications')), '{}'),
      left(coalesce(app ->> 'description', ''), 4000)
    )
    on conflict (user_id) do nothing;
  exception when others then
    raise warning 'supplier application not created for user %: %', new.id, sqlerrm;
  end;
  return new;
end;
$$;

revoke all on function public.handle_new_supplier_user() from public, anon, authenticated;

drop trigger if exists on_auth_user_created_supplier on auth.users;
create trigger on_auth_user_created_supplier
  after insert on auth.users
  for each row execute function public.handle_new_supplier_user();

-- ── Row-level security ──────────────────────────────────────────────────────
alter table public.suppliers enable row level security;
alter table public.supplier_listings enable row level security;

drop policy if exists "suppliers read own" on public.suppliers;
create policy "suppliers read own" on public.suppliers
  for select to authenticated
  using (user_id = (select auth.uid()));

drop policy if exists "suppliers insert own" on public.suppliers;
create policy "suppliers insert own" on public.suppliers
  for insert to authenticated
  with check (user_id = (select auth.uid()));

drop policy if exists "suppliers update own" on public.suppliers;
create policy "suppliers update own" on public.suppliers
  for update to authenticated
  using (user_id = (select auth.uid()))
  with check (user_id = (select auth.uid()));

drop policy if exists "listings owned by approved supplier" on public.supplier_listings;
create policy "listings owned by approved supplier" on public.supplier_listings
  for all to authenticated
  using (supplier_id in (
    select s.id from public.suppliers s
    where s.user_id = (select auth.uid()) and s.status = 'approved'))
  with check (supplier_id in (
    select s.id from public.suppliers s
    where s.user_id = (select auth.uid()) and s.status = 'approved'));

-- ── Grants (new Supabase projects do not grant these automatically) ─────────
revoke all on public.suppliers, public.supplier_listings from anon;
grant select, insert, update on public.suppliers to authenticated;
grant select, insert, update, delete on public.supplier_listings to authenticated;
grant all on public.suppliers, public.supplier_listings to service_role;

-- ── Demand signals: how many saved formulations use each of my ingredients ──
create or replace function public.supplier_demand()
returns table (listing_id uuid, ingredient_name text, formulation_count bigint)
language sql
stable
security definer
set search_path = public
as $$
  select l.id,
         l.ingredient_name,
         (select count(*)
            from public.intelliform_projects p
           where jsonb_typeof(p.blend) = 'object'
             and exists (select 1 from jsonb_object_keys(p.blend) k
                          where lower(k) = lower(l.ingredient_name)))
    from public.supplier_listings l
    join public.suppliers s on s.id = l.supplier_id
   where s.user_id = auth.uid()
     and s.status = 'approved'
   order by 3 desc, l.ingredient_name;
$$;

revoke all on function public.supplier_demand() from public, anon;
grant execute on function public.supplier_demand() to authenticated;

-- ── Old single-row store from the first version (test data only) ────────────
drop table if exists public.supplier_store;
